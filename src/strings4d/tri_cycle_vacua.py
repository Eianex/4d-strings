"""Singlet and mass screens for the three-cycle in the ten-charge frame.

Charge and H entries are in sixths. A permitted entry need not have a
nonzero string amplitude. See notes/tri-cycle-vacua.md for the two cuts.
"""
from itertools import combinations, product

import numpy as np
import sympy as sp

# Six fundamental weights and three times the dual Gram form, visible block.
FUNDAMENTAL = np.array([
    [-1, 2, -2, -4, -2, -2], [-1, 2, -2, 2, -2, 4], [-1, 2, -2, 2, 4, -2],
    [-1, -4, 4, 2, -2, -2], [5, -4, -2, -4, -2, -2], [-1, 2, 4, 2, 4, 4],
], dtype=np.int64)
METRIC = np.array([
    [2, 2, 1, 1, -1, -1], [2, 4, 2, 1, -2, -2], [1, 2, 2, 0, -1, -1],
    [1, 1, 0, 2, -1, -1], [-1, -2, -1, -1, 2, 1], [-1, -2, -1, -1, 1, 2],
], dtype=np.int64)
# One weight of each multiplet. The last label is 6Y in positive helicity.
SM = {"Q": (0, 1, 1, -1), "U": (1, 0, 0, 4), "D": (1, 0, 0, -2),
      "L": (0, 0, 1, 3), "E": (0, 0, 0, -6)}
ORIGINAL = (47, 83, 86, 87, 90, 105)
BALANCED = (7, 44, 45, 90, 96, 105)


def sm_labels(charges):
    """Three Dynkin coordinates and six times hypercharge per row."""
    simple = [(FUNDAMENTAL[i] - FUNDAMENTAL[j]) @ METRIC for i, j in [(0, 1), (1, 2), (3, 4)]]
    hypercharge = np.array([0, -5, 1, -1, 1, 1]) * 6
    labels = charges[:, 4:] @ np.stack([*simple, hypercharge], axis=1)
    if np.any(labels % 36):
        raise ValueError("nonintegral visible labels")
    return labels // 36


def reduced_charges(charges):
    """Six integral coordinates on SM-neutral sums, returned times twelve.

    The sixth direction z is half the sixth entry in the original sixths.
    Its extension away from the SM-neutral subspace is immaterial.
    """
    change = np.array([[0, 2, 0, 0], [-1, 1, 0, 0], [0, -1, 0, 1], [0, -1, 1, 0]])
    axes = np.ones((4, 4), dtype=np.int64) - 2*np.eye(4, dtype=np.int64)
    z = charges[:, 5] * 6
    extra = charges[:, 4:] @ METRIC[:, 0] * 2
    hidden = charges[:, :4] @ change @ axes + z[:, None] // 3
    return np.column_stack([hidden, extra, z])


class Spectrum:
    """Use stable row numbers from the first deformation, retaining multiplicities."""

    def __init__(self, base, retained=None):
        self.q = np.array([r[1] for r in base], dtype=np.int64)
        self.h = np.array([r[2] for r in base], dtype=np.int64) + 3
        self.k = np.array([r[0] for r in base], dtype=np.int64)
        self.n = np.array([r[4] for r in base], dtype=np.int64)
        if retained is None:
            retained = base
        self.active = tuple(i for i, row in enumerate(base) if row in retained)
        if [base[i] for i in self.active] != retained:
            raise ValueError("the deformed spectrum must be an ordered subset of the input")
        self.labels = sm_labels(self.q)
        self.reduced = reduced_charges(self.q)
        self.neutral = self.weights((0, 0, 0, 0))
        self.trace = self.n[list(self.active)] @ self.q[list(self.active)]

    def weights(self, target):
        return tuple(i for i in self.active if tuple(self.labels[i]) == tuple(target))

    def pairs(self, name):
        label = np.array(SM[name])
        return self.weights(label), self.weights(-label)

    def yukawas(self, up):
        """One neutral combination of SM weights of Q, U/D and a Higgs."""
        quarks = self.weights(SM["Q"])
        singlets = self.weights((0, -1, 0, 4 if up else -2))
        higgs = self.weights((0, 0, -1, -3 if up else 3))
        return list(product(quarks, singlets, higgs))


class Support:
    """Exact completion by linearly independent nonzero singlet rows."""

    def __init__(self, spectrum, indices):
        self.s = spectrum
        self.ids = tuple(indices)
        if not set(self.ids) <= set(self.s.neutral):
            raise ValueError("support contains an absent or SM-charged weight")
        self.columns = sp.Matrix(self.s.q[list(self.ids)].T)
        if self.columns.rank() != len(self.ids):
            raise ValueError("the support does not have unique completions")
        self.left = (self.columns.T * self.columns).inv() * self.columns.T

    def balance(self):
        rhs = -sp.Matrix(self.s.trace)
        solution = self.left * rhs
        if self.columns * solution != rhs or not all(a > 0 for a in solution):
            return None
        return tuple(solution)

    def completion(self, external):
        """All ten charges, nonnegative integer insertions, no degree cap."""
        if not set(external) <= set(self.s.active):
            raise ValueError("external row absent")
        target = -sp.Matrix(self.s.q[list(external)].sum(axis=0))
        n = self.left * target
        if not all(v.is_Integer and v >= 0 for v in n) or self.columns * n != target:
            return None
        return tuple(map(int, n))

    def selected(self, external):
        n = self.completion(external)
        if n is None or sum(n) + len(external) < 3:
            return None
        fields = [*external, *np.repeat(self.ids, n)]
        if sum(int(self.s.k[i]) for i in fields) % 6:
            return None
        # The scalar H labels sum to one per field. For a d-point term
        # the d-3 picture changes must remove exactly the excess over (1,1,1).
        h = self.s.h[fields].sum(axis=0)
        if np.any(h < 6) or np.any(h % 6):
            return None
        return n

    def allowed(self, external_tuples):
        return {indices: n for indices in external_tuples
                if (n := self.selected(indices)) is not None}

    def masses(self, name):
        return self.allowed(product(*self.s.pairs(name)))


def _signed_minors(rows):
    """Integer exterior product of five rows in dimension six, for a batch."""
    minors = {(): 1}
    for i in range(5):
        minors = {
            cols: sum((-1)**(j+i) * rows[:, i, col] * minors[cols[:j] + cols[j+1:]]
                      for j, col in enumerate(cols))
            for cols in combinations(range(6), i+1)
        }
    return np.stack(list(minors.values())[::-1], axis=1) * np.array([1, -1, 1, -1, 1, -1])


def positive_frames(columns):
    """Indices of six-column bases spanning (1,1,1,1,0,0) strictly positively.

    Input shape (batch, 6, 6), final axis lists the columns. For the charges
    here each entry has absolute value at most three. Even after row
    subtraction each signed minor is bounded by 5! * 6**5.
    """
    m = np.array(columns, dtype=np.int64, copy=True)
    if m.ndim != 3 or m.shape[1:] != (6, 6) or np.any(np.abs(m) > 3):
        raise ValueError("expected six small integer columns per frame")
    m[:, :3] -= m[:, 3:4]
    ray = _signed_minors(m[:, [0, 1, 2, 4, 5]])
    scale = (ray * m[:, 3]).sum(axis=1)
    return ((ray * np.sign(scale[:, None])) > 0).all(axis=1)


def independent_supports(spectrum):
    """Scan all diagonal D candidates. Does not impose off-diagonal D or F."""
    neutral = np.array([i for i in spectrum.neutral if np.any(spectrum.q[i])])
    if np.any(spectrum.reduced[neutral] % 12):
        raise ValueError("nonintegral singlet coordinates")
    coords = spectrum.reduced // 12
    target = reduced_charges(-spectrum.trace[None, :])
    if not np.array_equal(target, [[144, 144, 144, 144, 0, 0]]):
        raise ValueError("unexpected anomalous direction")
    # Positive balance of z at full rank requires at least one of each sign.
    neg, pos, zero = (neutral[np.sign(coords[neutral, 5]) == s] for s in (-1, 1, 0))
    keep = []
    examined = 0
    for b in range(1, len(neg) + 1):
        for c in range(1, min(6-b, len(pos)) + 1):
            other = np.array(list(combinations(zero, 6-b-c)), dtype=np.int64)
            for x, y in product(combinations(neg, b), combinations(pos, c)):
                indices = np.column_stack((other, np.tile(x+y, (len(other), 1))))
                examined += len(indices)
                for start in range(0, len(indices), 16384):
                    batch = indices[start:start+16384]
                    ok = positive_frames(coords[batch].transpose(0, 2, 1))
                    if ok.any():
                        keep.append(batch[ok])
    return examined, np.vstack(keep) if keep else np.empty((0, 6), dtype=np.int64)


class FrameScreen:
    """Exact batch of independent charge bases. Exponents are found by Cramer's rule."""

    def __init__(self, spectrum, indices):
        self.s = spectrum
        self.ids = indices
        m = (spectrum.reduced[indices] // 12).transpose(0, 2, 1)
        if not positive_frames(m).all():
            raise ValueError("expected strictly positive bases")
        self.adj = np.stack([(-1)**i * _signed_minors(np.delete(m, i, axis=1))
                             for i in range(6)], axis=2)
        det = (m[:, 0] * self.adj[:, :, 0]).sum(axis=1)
        self.adj *= np.sign(det)[:, None, None]
        self.den = np.abs(det)[:, None, None]
        assert np.array_equal(m @ self.adj, self.den * np.eye(6, dtype=np.int64))
        # Verify the original, unreduced ten equations for every survivor.
        v = (self.adj[:, :, :4].sum(axis=2) * 12)[:, :, None]
        assert np.all(v > 0)
        assert np.all(self.s.q[indices].transpose(0, 2, 1) @ v == -self.den * self.s.trace[:, None])

    def degrees(self, external):
        """One column per external tuple. Zero denotes a veto, positive entries include VEVs."""
        ext = np.array(external, dtype=np.int64)
        rhs = -self.s.reduced[ext].sum(axis=1)
        if np.any(rhs % 12) or np.any(self.s.labels[ext].sum(axis=1)):
            raise ValueError("expected SM-neutral tuples with integral coordinates")
        top = self.adj @ (rhs.T // 12)
        valid = ((top >= 0) & (top % self.den == 0)).all(axis=1)
        n = top // self.den
        q = self.s.q[self.ids].transpose(0, 2, 1) @ n + self.s.q[ext].sum(axis=1).T
        assert np.all((q == 0).all(axis=1) | ~valid)
        deg = n.sum(axis=1) + ext.shape[1]
        twist = (n*self.s.k[self.ids][:, :, None]).sum(axis=1) + self.s.k[ext].sum(axis=1)
        h = n.transpose(0, 2, 1) @ self.s.h[self.ids] + self.s.h[ext].sum(axis=1)
        valid &= (deg >= 3) & (twist % 6 == 0) & ((h >= 6) & (h % 6 == 0)).all(axis=2)
        return np.where(valid, deg, 0)

    def mass_bound(self, name):
        """Maximum matching of allowed entries, expanding all copies."""
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import maximum_bipartite_matching

        p, m = self.s.pairs(name)
        if not p or not m:
            return np.zeros(len(self.ids), dtype=np.int64)
        entries = self.degrees(list(product(p, m))) > 0
        patterns, which = np.unique(entries, axis=0, return_inverse=True)
        ranks = []
        for pattern in patterns:
            graph = pattern.reshape(len(p), len(m))
            graph = np.repeat(graph, self.s.n[list(p)], axis=0)
            graph = np.repeat(graph, self.s.n[list(m)], axis=1)
            match = maximum_bipartite_matching(csr_matrix(graph))
            ranks.append(int(np.count_nonzero(match >= 0)))
        return np.array(ranks)[which.reshape(-1)]
