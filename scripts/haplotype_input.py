"""Write ChromoPainter's input for one chromosome: the public reference people, then you."""
import argparse
import subprocess

import numpy as np

FORM = "%POS\t%REF\t%ALT[\t%GT]\n"


def bcftools(*args):
    return subprocess.run(["bcftools", *args], capture_output=True, text=True, check=True).stdout


def genotypes(text):
    """Phased genotypes by position and alleles."""
    rows = (line.split("\t") for line in text.splitlines())
    return {tuple(r[:3]): r[3:] for r in rows}


def alleles(fields, expected):
    """The two alleles of each phased genotype of one line, as an array of "0" and "1" bytes.

    None if anything is missing or unphased.
    """
    codes = np.frombuffer(("\t".join(fields) + "\t").encode(), "u1")
    if len(codes) != 4 * expected:
        return None
    codes = codes.reshape(-1, 4)
    if (codes[:, 1] != ord("|")).any() or not np.isin(codes[:, [0, 2]], (48, 49)).all():
        return None
    return codes[:, [0, 2]]


def read_reference(path, keys, columns, people, out):
    """Write the reference people's alleles into out, each site at the place keys gives it.

    The file is read line by line. A large chromosome holds about 140 million genotypes here, and
    keeping them all as Python strings needs several gigabytes, more than a small laptop has.
    """
    seen = np.zeros(len(out), bool)
    with subprocess.Popen(["bcftools", "query", "-f", FORM, path], stdout=subprocess.PIPE, text=True) as p:
        for line in p.stdout:
            pos, ref, alt, rest = line.rstrip("\n").split("\t", 3)
            i = keys.get((pos, ref, alt))
            if i is None:
                continue
            two = alleles(rest.split("\t"), people)
            if two is None:
                raise SystemExit(f"Missing or unphased genotype at position {pos}")
            out[i, :-2] = two[columns].reshape(-1)
            seen[i] = True
    if p.returncode:
        raise SystemExit(f"bcftools failed on {path}")
    return seen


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
    names = bcftools("query", "-l", a.reference).split()
    row = {s: i for i, s in enumerate(names)}
    missing = [s for s in people if s not in row]
    if missing:
        raise SystemExit(f"{len(missing)} reference people are not in the data, such as {missing[0]}")
    columns = [row[s] for s in people]

    wanted = [tuple(line.split()[1:4]) for line in open(a.snps)]
    keys = {key: i for i, key in enumerate(wanted)}
    out = np.zeros((len(wanted), 2 * (len(people) + 1)), "u1")
    in_reference = read_reference(a.reference, keys, columns, len(names), out)

    # -T also returns other variants at the same place. The alleles decide.
    sites = f"{a.out}/sites"
    with open(sites, "w") as fh:
        fh.writelines("\t".join(line.split("\t")[:2]) + "\n" for line in open(a.snps))
    in_you = np.zeros(len(wanted), bool)
    for key, gt in genotypes(bcftools("query", "-T", sites, "-f", FORM, a.you)).items():
        i = keys.get(key)
        if i is None:
            continue
        two = alleles(gt, 1)
        if two is None:
            raise SystemExit(f"Missing or unphased genotype at position {key[0]}")
        out[i, -2:] = two.reshape(-1)
        in_you[i] = True

    keep = in_reference & in_you
    pos = [int(wanted[i][0]) for i in np.flatnonzero(keep)]
    if len(pos) < 100:
        raise SystemExit(f"Only {len(pos)} SNPs in common with the painted reference")
    gmap = np.array([line.split()[2:4] for line in open(a.map)], float)
    copies = out[keep]

    with open(f"{a.out}/haplotypes", "w") as fh:
        fh.write(f"{copies.shape[1]}\n{len(pos)}\nP {' '.join(map(str, pos))}\n")
        fh.writelines(copies[:, j].tobytes().decode() + "\n" for j in range(copies.shape[1]))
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
