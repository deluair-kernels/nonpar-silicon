"""Emit a two-export, position independent arm64 Mach-O dylib."""

from pathlib import Path
import struct
import subprocess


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
    load(10, 0, 6)
    cmp(8, 9)
    branch("left", 0)
    load(11, 0, 8)
    cmp(10, 11)
    branch("left", 13)
    emit(0xCB0600EC)  # sub x12,x7,x6
    add(3, 3, 12)
    label("right")
    cmp(8, 9)
    branch("next", 0)
    load(10, 0, 8)
    inc(8)
    branch("write")
    label("left")
    inc(6)
    label("write")
    store(10, 1, 5)
    inc(5)
    branch("merge")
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
    label("dot")
    emit(0x6F00E400)  # movi v0.2d,#0
    label("pair")
    emit(0xF100085F)
    branch("tail", 3)
    emit(0x3CC10401, 0x3CC10422, 0x4E62CC20, 0xD1000842)  # ldr q1/q2; fmla v0.2d; sub
    branch("pair")
    label("tail")
    emit(0x7E70D800, 0xF100005F)
    branch("return", 0)
    emit(0xFD400001, 0xFD400022, 0x1F420020)
    label("return")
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
    return words(*ins), 4 * labels["dot"]


def build():
    page = 16384
    body, dot = code()
    start = 1024
    names = [b"_inversions\0", b"_dot\0"]
    nodes = [b"\x03\0" + uleb(i) + b"\0" for i in (start, start + dot)]
    root = 4 + sum(map(len, names))
    trie = (
        b"\0\2"
        + names[0]
        + uleb(root)
        + names[1]
        + uleb(root + len(nodes[0]))
        + b"".join(nodes)
    )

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
                page,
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
        words(2, 24, page + 64, 0, page + 64, 8),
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
        + trie.ljust(page, b"\0")
    )
    subprocess.run(["codesign", "-s", "-", str(path)], check=True)


if __name__ == "__main__":
    build()
