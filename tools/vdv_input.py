"""Assemble the vdv_fit input from a terminal_dist_fit VIX input (VIX options
with parity forwards as futures) and the SPX block of a vix_joint_fit input.

usage: python tools/vdv_input.py vix_terminal.txt vix_joint.txt out.txt
           --vix-spot 17.39 [--k 8 12 16 24 32 48] [--paths 32768] [--seed 1]
           [--substeps 8]
"""
import argparse


def read_lines(path):
    with open(path, encoding="utf-8") as f:
        return [ln.strip() for ln in f if ln.strip()]


def vix_block(lines):
    i = 0
    if lines[i].startswith("families"):
        i += 1
    if lines[i].startswith("truncate"):
        i += 1
    word, n = lines[i].split()
    if word != "slices":
        raise SystemExit("VIX input: expected 'slices n'")
    i += 1
    out = [f"vix_slices {n}"]
    for _ in range(int(n)):
        head = lines[i].split()
        out.append(lines[i])
        i += 1
        out.extend(lines[i:i + int(head[3])])
        i += int(head[3])
    return out


def spx_block(lines):
    i = next(j for j, ln in enumerate(lines) if ln.split()[0] == "spx")
    n = int(lines[i].split()[1])
    i += 1
    out = [f"spx_slices {n}"]
    for _ in range(n):
        head = lines[i].split()
        out.append(lines[i])
        i += 1
        out.extend(lines[i:i + int(head[4])])
        i += int(head[4])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("vix_input")
    ap.add_argument("joint_input")
    ap.add_argument("output")
    ap.add_argument("--vix-spot", type=float, required=True)
    ap.add_argument("--k", type=float, nargs="+", default=[8, 12, 16, 24, 32, 48])
    ap.add_argument("--paths", type=int, default=32768)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--substeps", type=int, default=8)
    a = ap.parse_args()
    out = [f"vix_spot {a.vix_spot:g}", "k " + " ".join(f"{k:g}" for k in a.k), f"paths {a.paths}",
           f"seed {a.seed}", f"substeps {a.substeps}"]
    out += vix_block(read_lines(a.vix_input))
    out += spx_block(read_lines(a.joint_input))
    with open(a.output, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
