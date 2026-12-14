#!/usr/bin/env python3
"""Cross-check the emulator's compressed-instruction decoder against LLVM.

For every distinct 16-bit instruction in the RV32IMAFC firmware, LLVM's
disassembly of the compressed form is compared with LLVM's disassembly of the
32-bit instruction the emulator expands it to (`cpu::expand_compressed`).
Branch and jump targets are compared as offsets from the instruction.

usage: tools/check_rvc.py   (after `make firmware` and building the rvc_expand example)
"""
import glob, re, subprocess, sys, tempfile, os

ELF = "firmware/target/riscv32imafc-unknown-none-elf/release/tcb-firmware"
TOOLS = glob.glob(os.path.expanduser("~/.rustup/toolchains/*/lib/rustlib/*/bin/"))[0]
OBJDUMP, OBJCOPY = TOOLS + "llvm-objdump", TOOLS + "llvm-objcopy"
LINE = re.compile(r"^\s*([0-9a-f]+):\s+([0-9a-f]{4}(?:[0-9a-f]{4})?)\s+(\S+)\s*(.*)$")
TARGET = re.compile(r"^(.*?)(0x[0-9a-f]+)(?: <[^>]*>)?$")


def disasm(path, mattr):
    args = ["-D", "--section=.data"] if path.endswith(".o") else ["-d"]
    out = subprocess.run([OBJDUMP, *args, f"--mattr={mattr}", path],
                         capture_output=True, text=True, check=True).stdout
    for l in out.splitlines():
        m = LINE.match(l)
        if m:
            yield int(m.group(1), 16), m.group(2), m.group(3), m.group(4).strip()


def norm(addr, mnem, ops):
    """Make branch/jump targets relative to the instruction."""
    if mnem in ("j", "jal", "beqz", "bnez", "beq", "bne", "blt", "bge", "bltu", "bgeu", "bltz", "bgez", "blez", "bgtz"):
        m = TARGET.match(ops)
        if m:
            ops = f"{m.group(1)}{int(m.group(2), 16) - addr:+d}"
    # c.mv is defined as `add rd, x0, rs2`; LLVM prints the compressed form as `mv`.
    m = re.match(r"^(\w+), zero, (\w+)$", ops)
    if mnem == "add" and m:
        mnem, ops = "mv", f"{m.group(1)}, {m.group(2)}"
    return f"{mnem} {ops}"


compressed = {}
for addr, enc, mnem, ops in disasm(ELF, "+f,+c,+a"):
    if len(enc) == 4 and enc not in compressed:
        compressed[enc] = norm(addr, mnem, ops)
encs = sorted(compressed)
exp = subprocess.run(["target/release/examples/rvc_expand"], input="\n".join(encs) + "\n",
                     capture_output=True, text=True, check=True).stdout.split()
bad = [e for e, x in zip(encs, exp) if x == "none"]
with tempfile.TemporaryDirectory() as d:
    raw, obj = f"{d}/x.bin", f"{d}/x.o"
    with open(raw, "wb") as f:
        for x in exp:
            f.write(int(x if x != "none" else "0", 16).to_bytes(4, "little"))
    subprocess.run([OBJCOPY, "-I", "binary", "-O", "elf32-littleriscv", raw, obj], check=True)
    expanded = [norm(a, m, o) for a, _, m, o in disasm(obj, "+f,+a")]
    assert len(expanded) == len(encs), (len(expanded), len(encs))
mism = [(e, compressed[e], x) for e, x in zip(encs, expanded) if compressed[e] != x and e not in bad]
print(f"{len(encs)} distinct compressed instructions; {len(bad)} rejected by the emulator; {len(mism)} mismatches")
for e, c, x in mism[:20]:
    print(f"  {e}: llvm '{c}'  emulator expansion '{x}'")
for e in bad[:20]:
    print(f"  {e}: llvm '{compressed[e]}', emulator: illegal")
sys.exit(1 if mism or bad else 0)
