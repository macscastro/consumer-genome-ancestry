"""The qpAdm method in numpy: fit a person as a mixture of source populations, using f4-statistics.

A model says that the person is w1*source1 + w2*source2 + ..., with weights that add up to 1. If so,
f4(person - mixture, right1; right1 - rightj) is zero for every right population j. The misfit
is a chi-square that takes the covariance from a block jackknife. The weights are those with the
smallest misfit. This is the rank test of Haak et al. 2015, written in terms of the weights.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2

BLOCK = 5_000_000  # bases, about 5 cM, as in ADMIXTOOLS


def read_bed(prefix):
    """Yield (chromosome, positions, genotypes[SNP, person]) with -1 for a missing genotype."""
    with open(f"{prefix}.fam") as fh:
        n = sum(1 for _ in fh)
    with open(f"{prefix}.bim") as fh:
        bim = [line.split() for line in fh]
    chrom, pos = np.array([r[0] for r in bim]), np.array([int(r[3]) for r in bim])
    raw = np.memmap(f"{prefix}.bed", np.uint8, mode="r")
    assert bytes(raw[:3]) == b"\x6c\x1b\x01", "not a PLINK .bed file"
    raw = raw[3:].reshape(len(bim), (n + 3) // 4)
    code = np.array([2, -1, 1, 0], np.int8)
    for c in dict.fromkeys(chrom):
        rows = np.flatnonzero(chrom == c)
        two_bits = (raw[rows][:, :, None] >> np.array([0, 2, 4, 6], np.uint8)) & 3
        yield c, pos[rows], code[two_bits.reshape(len(rows), -1)[:, :n]]


class F4:
    """Sums of products of allele frequencies per block. Every f4 can be read from them."""

    def __init__(self, prefix, population_of):
        """population_of: one name for each person in the .fam file, or None to skip them."""
        self.names = sorted({p for p in population_of if p})
        self.at = {p: k for k, p in enumerate(self.names)}
        members = [np.array([k for k, p in enumerate(population_of) if p == name])
                   for name in self.names]
        products, sizes = [], []
        for _, pos, genotypes in read_bed(prefix):
            freq = np.empty((len(pos), len(self.names)))
            for k, people in enumerate(members):
                g = genotypes[:, people]
                seen = (g >= 0).sum(1)
                freq[:, k] = np.where(seen, np.where(g >= 0, g, 0).sum(1) / np.maximum(2 * seen, 1),
                                      np.nan)
            whole = ~np.isnan(freq).any(1)
            freq, block = freq[whole] - 0.5, pos[whole] // BLOCK
            for b in np.unique(block):
                x = freq[block == b]
                products.append(x.T @ x)
                sizes.append(len(x))
        self.products, self.sizes = np.array(products), np.array(sizes, float)
        self.n_snps, self.n_blocks = int(self.sizes.sum()), len(sizes)

    def matrix(self, left, right):
        """f4(l, base; r, right1) up to the base, as sums per block: [block, left, right - 1]."""
        l, r = [self.at[p] for p in left], [self.at[p] for p in right]
        x = self.products[:, l][:, :, r]
        return x[:, :, 1:] - x[:, :, :1]

    def fit(self, target, sources, right):
        """Return chi-square, degrees of freedom, p-value, weights and standard errors."""
        n, total = self.sizes, self.sizes.sum()
        sums = self.matrix([target, *sources], right)
        mean = sums.sum(0) / total
        # Leave out one block at a time (delete-m jackknife for blocks of unequal size).
        without = (sums.sum(0) - sums) / (total - n)[:, None, None]
        h = total / n
        pseudo = h[:, None, None] * mean - (h - 1)[:, None, None] * without
        centre = (pseudo / h[:, None, None]).sum(0)
        scaled = (pseudo - centre) / np.sqrt((h - 1) * len(n))[:, None, None]

        def contrast(free):
            return np.concatenate([[1.0], -free, [free.sum() - 1.0]])

        def misfit(free):
            v = contrast(free)
            r = v @ mean
            d = np.einsum("l,blr->br", v, scaled)
            return r @ np.linalg.solve(d.T @ d, r)

        def solve(m, inverse):
            """Best weights for a fixed covariance: ordinary weighted least squares."""
            y, x = m[0] - m[-1], (m[1:-1] - m[-1]).T
            return np.linalg.solve(x.T @ inverse @ x, x.T @ inverse @ y)

        def inverse_at(free):
            d = np.einsum("l,blr->br", contrast(free), scaled)
            return np.linalg.inv(d.T @ d)

        k = len(sources) - 1
        free = np.full(k, 1 / (k + 1))
        if k:
            for _ in range(20):
                free = solve(mean, inverse_at(free))
            free = minimize(misfit, free, method="Nelder-Mead",
                            options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 4000}).x
        chisq, dof = float(misfit(free)), len(right) - 1 - k
        weights = np.append(free, 1 - free.sum())
        se = np.zeros(k + 1)
        if k:
            inverse = inverse_at(free)
            left_out = np.array([solve(m, inverse) for m in without])
            left_out = np.column_stack([left_out, 1 - left_out.sum(1)])
            full = solve(mean, inverse)
            full = np.append(full, 1 - full.sum())
            pseudo = h[:, None] * full - (h - 1)[:, None] * left_out
            centre = (pseudo / h[:, None]).sum(0)
            se = np.sqrt((((pseudo - centre) ** 2) / (h - 1)[:, None]).mean(0))
        return {"sources": tuple(sources), "right": tuple(right), "chisq": chisq, "dof": dof,
                "p": float(chi2.sf(chisq, dof)), "weights": weights.tolist(), "se": se.tolist()}
