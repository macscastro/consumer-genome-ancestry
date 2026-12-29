"""Write ChromoPainter's input for one chromosome: the public reference people, then you."""
import argparse
import subprocess

import numpy as np


def bcftools(*args):
    return subprocess.run(["bcftools", *args], capture_output=True, text=True, check=True).stdout


def genotypes(text):
    """Phased genotypes by position and alleles."""
    rows = (line.split("\t") for line in text.splitlines())
    return {tuple(r[:3]): r[3:] for r in rows}


def rates(pos, map_pos, map_cm):
    """Recombination per bp between each SNP and the next one. The last is 0."""
    cm = np.interp(pos, map_pos, map_cm)
    return np.append(np.maximum(np.diff(cm) / 100 / np.diff(pos), 1e-15), 0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("snps", "reference", "you", "people", "map", "out"):
        p.add_argument(f"--{name}", required=True)
    a = p.parse_args()

    people = [line.split("\t")[0] for line in open(a.people).read().splitlines()[1:]]
    row = {s: i for i, s in enumerate(bcftools("query", "-l", a.reference).split())}
    missing = [s for s in people if s not in row]
    if missing:
        raise SystemExit(f"{len(missing)} reference people are not in the data, such as {missing[0]}")
    columns = [row[s] for s in people]
    form = "%POS\t%REF\t%ALT[\t%GT]\n"
    reference = genotypes(bcftools("query", "-f", form, a.reference))
    # -T also returns other variants at the same place. The alleles decide.
    sites = f"{a.out}/sites"
    with open(sites, "w") as fh:
        fh.writelines("\t".join(line.split("\t")[:2]) + "\n" for line in open(a.snps))
    you = genotypes(bcftools("query", "-T", sites, "-f", form, a.you))

    pos, rows = [], []
    for line in open(a.snps):
        key = tuple(line.split()[1:4])
        if key not in reference or key not in you:
            continue
        g = "".join([reference[key][i] for i in columns] + you[key])
        codes = np.frombuffer(g.encode(), "u1").reshape(-1, 3)
        if len(codes) != len(people) + 1 or (codes[:, 1] != ord("|")).any() or not np.isin(codes[:, [0, 2]], (48, 49)).all():
            raise SystemExit(f"Missing or unphased genotype at position {key[0]}")
        pos.append(int(key[0]))
        rows.append(codes[:, [0, 2]].reshape(-1))
    if len(pos) < 100:
        raise SystemExit(f"Only {len(pos)} SNPs in common with the painted reference")
    gmap = np.array([line.split()[2:4] for line in open(a.map)], float)
    copies = np.array(rows).T

    with open(f"{a.out}/haplotypes", "w") as fh:
        fh.write(f"{len(copies)}\n{len(pos)}\nP {' '.join(map(str, pos))}\n")
        fh.writelines(c.tobytes().decode() + "\n" for c in copies)
    with open(f"{a.out}/rates", "w") as fh:
        fh.write("start.pos recom.rate.perbp\n")
        fh.writelines(f"{x} {r:.8e}\n" for x, r in zip(pos, rates(pos, gmap[:, 1], gmap[:, 0])))
    with open(f"{a.out}/ids", "w") as fh:
        fh.writelines(f"{s} {s} 1\n" for s in people)
        fh.write("YOU TARGET 1\n")
    with open(f"{a.out}/donors", "w") as fh:
        fh.writelines(f"{s} D\n" for s in people)
        fh.write("TARGET R\n")


if __name__ == "__main__":
    main()
