"""Losslessly read selected time slices from public ARCO Blosc chunks with HTTPS ranges."""
import ctypes as ct
from ctypes.util import find_library
from math import prod
import re
import struct

import numpy as np


def ranged(session, url, start, end, etag=None):
    headers = {"Range": f"bytes={start}-{end}"}
    if etag is not None:
        headers["If-Match"] = etag
    response = session.get(url, headers=headers, timeout=(15, 180), stream=True)
    with response:
        response.raise_for_status()
        m = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
        if response.status_code != 206 or m is None:
            raise ValueError(f"Object did not honor HTTP Range: {response.status_code} {url}")
        actual_start, actual_end, size = map(int, m.groups())
        if actual_start != start or actual_end != min(end, size - 1):
            raise ValueError(f"Unexpected HTTP Content-Range {m[0]} for {start}-{end}")
        data = response.content
        if len(data) != actual_end - actual_start + 1:
            raise ValueError(f"Incomplete HTTP range {m[0]}")
        return data, response.headers.get("ETag"), size


blosc = ct.CDLL(find_library("blosc") or "libblosc.so.1")
blosc.blosc_init()
blosc.blosc_getitem.argtypes = [ct.c_void_p, ct.c_int, ct.c_int, ct.c_void_p]
blosc.blosc_getitem.restype = ct.c_int


def read_times(session, url, shape, dtype, hours):
    if any(not 0 <= hour < shape[0] for hour in hours):
        raise ValueError(f"Time index outside chunk for {url}: {hours}")
    header_data, etag, wire_size = ranged(session, url, 0, 8191)
    version, _, flags, itemsize, nbytes, blocksize, compressed_size = struct.unpack("<BBBBIII", header_data[:16])
    dtype = np.dtype(dtype)
    if version != 2 or compressed_size != wire_size or nbytes != prod(shape) * dtype.itemsize:
        raise ValueError(f"Unexpected Blosc header for {url}")
    if itemsize != dtype.itemsize or not blocksize or etag is None:
        raise ValueError(f"Unsupported Blosc itemsize, blocksize, or missing ETag for {url}")
    sample_count = prod(shape[1:])
    sample_bytes = sample_count * itemsize
    result = {}
    received = len(header_data)
    if flags & 2:
        for hour in hours:
            start = 16 + hour * sample_bytes
            data, _, _ = ranged(session, url, start, start + sample_bytes - 1, etag)
            result[hour] = np.frombuffer(data, dtype=dtype).reshape(shape[1:])
            received += len(data)
        return result, received, wire_size
    blocks = (nbytes + blocksize - 1) // blocksize
    header_end = 16 + blocks * 4
    if header_end > len(header_data):
        header_data, _, _ = ranged(session, url, 0, header_end - 1, etag)
        received += len(header_data)
    offsets = np.frombuffer(header_data, dtype="<u4", count=blocks, offset=16)
    sorted_offsets = sorted(offsets.tolist())
    if not sorted_offsets or sorted_offsets[0] < header_end or sorted_offsets[-1] >= wire_size:
        raise ValueError(f"Invalid Blosc offsets for {url}")
    offset_ends = dict(zip(sorted_offsets, sorted_offsets[1:] + [wire_size]))
    if len(offset_ends) != blocks:
        raise ValueError(f"Nonunique Blosc offsets for {url}")
    ranges = []
    for hour in hours:
        first = hour * sample_bytes // blocksize
        last = ((hour + 1) * sample_bytes - 1) // blocksize
        physical = sorted(offsets[first:last + 1].tolist())
        for start in physical:
            ranges.append((start, offset_ends[start]))
    merged = []
    for start, end in sorted(ranges):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))

    raw = bytearray(compressed_size)
    raw[:header_end] = header_data[:header_end]
    for start, end in merged:
        data, _, _ = ranged(session, url, start, end - 1, etag)
        raw[start:end] = data
        received += len(data)
    src = (ct.c_char * len(raw)).from_buffer(raw)
    for hour in hours:
        dest = np.empty(shape[1:], dtype=dtype)
        status = blosc.blosc_getitem(src, hour * sample_count, sample_count, dest.ctypes.data)
        if status != sample_bytes:
            raise ValueError(f"Blosc returned {status} bytes, expected {sample_bytes}")
        result[hour] = dest
    return result, received, wire_size
