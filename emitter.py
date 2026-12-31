"""Emit a five-export, position independent arm64 Mach-O dylib."""

import struct
import subprocess
from pathlib import Path


def words(*values):
    return struct.pack("<" + "I" * len(values), *values)


def uleb(n):
    return bytes([n]) if n < 128 else bytes([128 + n % 128]) + uleb(n >> 7)


def code():
    ins = []
    labels = {}

    def label(name):
        labels[name] = len(ins)

    def branch(name, cond=None):
        ins.append((name, cond))

    def emit(*ops):
        ins.extend(ops)

    def mov(d, s):
        emit(0xAA0003E0 | s << 16 | d)

    def add(d, a, b):
        emit(0x8B000000 | b << 16 | a << 5 | d)

    def cmp(a, b):
        emit(0xEB00001F | b << 16 | a << 5)

    def load(d, a, i):
        emit(0xF8607800 | i << 16 | a << 5 | d)

    def store(s, a, i):
        emit(0xF8207800 | i << 16 | a << 5 | s)

    def inc(d):
        emit(0x91000400 | d << 5 | d)

    def choose(d, a, b, cond):
        emit(0x9A800000 | b << 16 | cond << 12 | a << 5 | d)

    def increment_if(d, cond):
        emit(0x9A800400 | d << 16 | (cond ^ 1) << 12 | d << 5 | d)

    # x0 input, x1 scratch, x2 length. Alternate buffers after each pass.
    mov(3, 31)
    emit(0xD2800024)
    label("pass")
    cmp(4, 2)
    branch("done", 2)
    mov(5, 31)
    label("run")
    mov(6, 5)
    add(7, 5, 4)
    cmp(7, 2)
    branch("mid", 9)
    mov(7, 2)
    label("mid")
    mov(8, 7)
    add(9, 7, 4)
    cmp(9, 2)
    branch("merge", 9)
    mov(9, 2)
    label("merge")
    cmp(6, 7)
    branch("right", 0)
    cmp(8, 9)
    branch("left", 0)
    load(10, 0, 6)
    load(11, 0, 8)
    emit(0xCB0600EC)  # sub x12,x7,x6
    cmp(10, 11)
    # Signed LE selects the left on ties. Only GT contributes inversions.
    choose(10, 10, 11, 13)
    choose(12, 12, 31, 12)
    increment_if(6, 13)
    increment_if(8, 12)
    add(3, 3, 12)
    store(10, 1, 5)
    inc(5)
    branch("merge")
    label("right")
    mov(6, 8)
    label("left")
    load(10, 0, 6)
    inc(6)
    store(10, 1, 5)
    inc(5)
    cmp(5, 9)
    branch("left", 3)
    label("next")
    cmp(5, 2)
    branch("run", 3)
    mov(12, 0)
    mov(0, 1)
    mov(1, 12)
    add(4, 4, 4)
    branch("pass")
    label("done")
    mov(0, 3)
    emit(0xD65F03C0)
    for i, op in enumerate(ins):
        if isinstance(op, tuple):
            name, c = op
            off = labels[name] - i
            ins[i] = (
                0x14000000 | (off & 0x3FFFFFF)
                if c is None
                else 0x54000000 | ((off & 0x7FFFF) << 5) | c
            )
    return words(*ins)


def kernels():
    # Copy only relocation-free text. No system linker or runtime imports.
    obj = Path("target/kernels.o")
    obj.parent.mkdir(exist_ok=True)
    subprocess.run(
        ["clang", "-arch", "arm64", "-c", "kernels.s", "-o", obj], check=True
    )
    raw = obj.read_bytes()
    section = 32 + 72
    name, _, addr, size, offset, _, _, relocs = struct.unpack_from(
        "<16s16sQQIIII", raw, section
    )
    if name.rstrip(b"\0") != b"__text" or addr or relocs:
        raise ValueError("expected relocation-free text at address zero")
    base = raw[offset : offset + size]
    symbols = subprocess.check_output(["nm", "-gn", obj]).splitlines()
    exports = {
        sym: int(value, 16)
        for value, kind, sym in map(bytes.split, symbols)
        if kind == b"T"
    }
    if set(exports) != {b"_dot", b"_order", b"_midranks", b"_gather"}:
        raise ValueError("unexpected kernel exports")
    exports[b"_inversions"] = len(base)
    return base + code(), exports


def build():
    page = 16384
    body, exports = kernels()
    start = 1024
    root = 2 + sum(len(name) + 2 for name in exports)
    edges = bytearray([0, len(exports)])
    nodes = bytearray()
    for name, offset in exports.items():
        edges.extend(name + b"\0" + uleb(root + len(nodes)))
        terminal = b"\0" + uleb(start + offset)
        nodes.extend(uleb(len(terminal)) + terminal + b"\0")
    if len(edges) != root:
        raise ValueError("export offsets need more than one byte")
    trie = edges + nodes
    link_size = 136

    def segment(name, off, prot, sections=b""):
        return (
            struct.pack(
                "<II16sQQQQIIII",
                25,
                72 + len(sections),
                name,
                off,
                page,
                off,
                page if sections else link_size,
                prot,
                prot,
                int(bool(sections)),
                0,
            )
            + sections
        )

    section = struct.pack(
        "<16s16sQQIIIIIIII",
        b"__text",
        b"__TEXT",
        start,
        len(body),
        start,
        2,
        0,
        0,
        0x80000400,
        0,
        0,
        0,
    )
    commands = [
        segment(b"__TEXT", 0, 5, section),
        segment(b"__LINKEDIT", page, 1),
        words(13, 48, 24, 0, 65536, 65536) + b"@rpath/nonpar.dylib".ljust(24, b"\0"),
        words(50, 24, 1, 0xB0000, 0xB0000, 0),
        words(0x80000033, 16, page, len(trie)),
        words(2, 24, page + 128, 0, page + 128, 8),
        words(11, 80, *([0] * 18)),
    ]
    header = words(
        0xFEEDFACF, 0x100000C, 0, 6, len(commands), sum(map(len, commands)), 0x85, 0
    )
    path = Path("target/nonpar.dylib")
    path.parent.mkdir(exist_ok=True)
    path.unlink(missing_ok=True)
    path.write_bytes(
        ((header + b"".join(commands)).ljust(start, b"\0") + body).ljust(page, b"\0")
        + trie.ljust(link_size, b"\0")
    )
    subprocess.run(["codesign", "-s", "-", str(path)], check=True)


if __name__ == "__main__":
    build()
