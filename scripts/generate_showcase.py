#!/usr/bin/env python3
"""
Generate a combined looping 8-bit Delta APNG (`assets/examples_showcase.png`)
running all 15 examples (example01..example15), pulsing each 3 times (0->max->0)
before transitioning to the next example in an infinite loop.
"""

import argparse
import struct
import subprocess
import tempfile
import zlib
from pathlib import Path

PNG_SIG = b"\x89PNG\r\n\x1a\n"


def make_chunk(ctype: bytes, data: bytes) -> bytes:
    crc = zlib.crc32(ctype + data) & 0xFFFFFFFF
    return struct.pack(">I", len(data)) + ctype + data + struct.pack(">I", crc)


def unfilter_scanlines(raw: bytes, w: int, h: int) -> bytearray:
    out = bytearray(w * h)
    stride = w + 1
    for y in range(h):
        row_off = y * stride
        ftype = raw[row_off]
        dst_off = y * w
        prev_off = (y - 1) * w
        if ftype == 0:
            out[dst_off : dst_off + w] = raw[row_off + 1 : row_off + 1 + w]
        elif ftype == 1:
            for x in range(w):
                a = out[dst_off + x - 1] if x > 0 else 0
                out[dst_off + x] = (raw[row_off + 1 + x] + a) & 0xFF
        elif ftype == 2:
            for x in range(w):
                b = out[prev_off + x] if y > 0 else 0
                out[dst_off + x] = (raw[row_off + 1 + x] + b) & 0xFF
        elif ftype == 3:
            for x in range(w):
                a = out[dst_off + x - 1] if x > 0 else 0
                b = out[prev_off + x] if y > 0 else 0
                out[dst_off + x] = (raw[row_off + 1 + x] + ((a + b) >> 1)) & 0xFF
        elif ftype == 4:
            for x in range(w):
                a = out[dst_off + x - 1] if x > 0 else 0
                b = out[prev_off + x] if y > 0 else 0
                c = out[prev_off + x - 1] if (x > 0 and y > 0) else 0
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                out[dst_off + x] = (raw[row_off + 1 + x] + pr) & 0xFF
        else:
            raise ValueError(f"Unsupported PNG filter {ftype}")
    return out


def decode_apng_frames(path: Path):
    data = path.read_bytes()
    assert data[:8] == PNG_SIG
    pos = 8
    w = h = 0
    plte = trns = b""
    frames_meta = []
    cur_z = bytearray()
    cur_is_idat = False

    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        cdata = data[pos + 8 : pos + 8 + length]
        pos += 12 + length

        if ctype == b"IHDR":
            w, h, bit_depth, color_type = struct.unpack(">IIBB", cdata[:10])
            assert bit_depth == 8 and color_type == 3
        elif ctype == b"PLTE":
            plte = cdata
        elif ctype == b"tRNS":
            trns = cdata
        elif ctype == b"fcTL":
            if cur_z:
                frames_meta[-1].append(bytes(cur_z))
                cur_z = bytearray()
            seq, fw, fh, fx, fy, dnum, dden, disp, blend = struct.unpack(">IIIIIHHBB", cdata)
            frames_meta.append([fw, fh, fx, fy, disp, blend])
            cur_is_idat = len(frames_meta) == 1
        elif ctype == b"IDAT" and cur_is_idat:
            cur_z.extend(cdata)
        elif ctype == b"fdAT":
            cur_z.extend(cdata[4:])
        elif ctype == b"IEND":
            if cur_z:
                frames_meta[-1].append(bytes(cur_z))
                cur_z = bytearray()

    canvas = bytearray(w * h)
    composited = []
    for fw, fh, fx, fy, disp, blend, zbytes in frames_meta:
        raw = zlib.decompress(zbytes)
        sub = unfilter_scanlines(raw, fw, fh)
        if blend == 0:
            for y in range(fh):
                row_s = y * fw
                row_d = (fy + y) * w + fx
                canvas[row_d : row_d + fw] = sub[row_s : row_s + fw]
        else:
            for y in range(fh):
                row_s = y * fw
                row_d = (fy + y) * w + fx
                for x in range(fw):
                    v = sub[row_s + x]
                    if v != 0:
                        canvas[row_d + x] = v
        composited.append(bytes(canvas))
    return w, h, plte, trns, composited


def filter_indexed_adaptive(sub: bytes, w: int, h: int, is_delta: bool) -> bytes:
    out = bytearray(h * (w + 1))
    for y in range(h):
        cur = sub[y * w : (y + 1) * w]
        prev = sub[(y - 1) * w : y * w] if y > 0 else b"\x00" * w

        z_none = cur.count(0)
        z_up = sum(1 for x in range(w) if cur[x] == prev[x])
        ftype = 0
        best_z = z_none
        if z_up > best_z:
            best_z = z_up
            ftype = 2
        if not is_delta:
            z_sub = sum(1 for x in range(w) if cur[x] == (cur[x - 1] if x > 0 else 0))
            if z_sub > best_z:
                ftype = 1

        dst = y * (w + 1)
        out[dst] = ftype
        if ftype == 0:
            out[dst + 1 : dst + 1 + w] = cur
        elif ftype == 1:
            for x in range(w):
                out[dst + 1 + x] = (cur[x] - (cur[x - 1] if x > 0 else 0)) & 0xFF
        else:
            for x in range(w):
                out[dst + 1 + x] = (cur[x] - prev[x]) & 0xFF
    return bytes(out)


def encode_delta_apng(out_path: Path, w: int, h: int, plte: bytes, trns: bytes,
                      seq_frames: list[tuple[bytes, int, int]]) -> None:
    out = bytearray(PNG_SIG)
    ihdr = struct.pack(">IIBBBBB", w, h, 8, 3, 0, 0, 0)
    actl = struct.pack(">II", len(seq_frames), 0)
    out.extend(make_chunk(b"IHDR", ihdr))
    out.extend(make_chunk(b"PLTE", plte))
    if trns:
        out.extend(make_chunk(b"tRNS", trns))
    out.extend(make_chunk(b"acTL", actl))

    seq = 0
    prev_frame = None
    for fidx, (cur_frame, dnum, dden) in enumerate(seq_frames):
        if fidx == 0:
            filt = filter_indexed_adaptive(cur_frame, w, h, is_delta=False)
            zdata = zlib.compress(filt, level=9)
            fctl = struct.pack(">IIIIIHHBB", seq, w, h, 0, 0, dnum, dden, 0, 0)
            seq += 1
            out.extend(make_chunk(b"fcTL", fctl))
            out.extend(make_chunk(b"IDAT", zdata))
        else:
            assert prev_frame is not None
            min_x, max_x, min_y, max_y = w, -1, h, -1
            for y in range(h):
                off = y * w
                c_row = cur_frame[off : off + w]
                p_row = prev_frame[off : off + w]
                if c_row != p_row:
                    if y < min_y:
                        min_y = y
                    if y > max_y:
                        max_y = y
                    for x in range(w):
                        if c_row[x] != p_row[x]:
                            if x < min_x:
                                min_x = x
                            if x > max_x:
                                max_x = x
            if max_x < min_x:
                min_x = max_x = min_y = max_y = 0

            sw = max_x - min_x + 1
            sh = max_y - min_y + 1
            sub = bytearray(sw * sh)
            for y in range(sh):
                src_off = (min_y + y) * w + min_x
                dst_off = y * sw
                for x in range(sw):
                    cv = cur_frame[src_off + x]
                    sub[dst_off + x] = 0 if cv == prev_frame[src_off + x] else cv

            filt = filter_indexed_adaptive(bytes(sub), sw, sh, is_delta=True)
            zdata = zlib.compress(filt, level=9)
            fctl = struct.pack(">IIIIIHHBB", seq, sw, sh, min_x, min_y, dnum, dden, 0, 1)
            seq += 1
            fdat = struct.pack(">I", seq) + zdata
            seq += 1
            out.extend(make_chunk(b"fcTL", fctl))
            out.extend(make_chunk(b"fdAT", fdat))

        prev_frame = cur_frame

    out.extend(make_chunk(b"IEND", b""))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(bytes(out))


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate combined 15-example showcase APNG.")
    parser.add_argument("--build-dir", default="build", help="CMake build directory containing examples/")
    parser.add_argument("--output", default="assets/examples_showcase.png", help="Output APNG path")
    parser.add_argument("--loops", type=int, default=3, help="0->max->0 pulses per example")
    parser.add_argument("--step", type=int, default=2, help="Frame stride across 24-frame cycle")
    args = parser.parse_args()

    build_ex_dir = Path(args.build_dir) / "examples"
    seq_frames: list[tuple[bytes, int, int]] = []
    w = h = 0
    plte = trns = b""

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for i in range(1, 16):
            exe = build_ex_dir / f"example{i:02d}"
            png_out = tmp / f"example{i:02d}.png"
            subprocess.run([str(exe), "--png", str(png_out)], check=True)
            ew, eh, eplte, etrns, frames = decode_apng_frames(png_out)
            if i == 1:
                w, h, plte, trns = ew, eh, eplte, etrns
            else:
                assert (ew, eh) == (w, h) and eplte == plte

            cycle_indices = list(range(0, len(frames), args.step))
            delay_num = 4 * args.step  # 80 ms/frame at step=2
            for _ in range(args.loops):
                for idx in cycle_indices:
                    seq_frames.append((frames[idx], delay_num, 100))
            # Settling 0% rest frame before switching to the next example
            seq_frames.append((frames[0], 22, 100))

    out_path = Path(args.output)
    encode_delta_apng(out_path, w, h, plte, trns, seq_frames)
    size_kb = out_path.stat().st_size / 1024.0
    print(f"Generated {out_path} ({len(seq_frames)} frames, {size_kb:.1f} KB)")


if __name__ == "__main__":
    main()
