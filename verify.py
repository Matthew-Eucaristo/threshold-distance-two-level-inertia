#!/usr/bin/env python3
"""Independent exact verifier for arXiv:2612.02794 Conjecture 5.2 (h = 2)."""

from fractions import Fraction
import numpy as np

MINIMAL_15 = [
    (1, 1, 1, 9), (1, 1, 2, 4), (1, 1, 3, 3), (1, 2, 1, 7), (1, 3, 1, 6),
    (1, 5, 1, 5), (2, 1, 1, 5), (3, 1, 1, 3), (3, 3, 1, 1), (4, 2, 1, 1),
    (5, 1, 1, 2), (5, 1, 5, 1), (6, 1, 3, 1), (7, 1, 2, 1), (9, 1, 1, 1),
]

MAXIMAL_BOXES_6 = [
    (1, 1, 1, 8),
    (1, 2, 1, 6),
    (1, 4, 1, 5),
    (2, None, 1, 4),
    (2, None, 2, 3),
    (2, None, None, 2),
]


def reversal(sig):
    t1, s1, t2, s2 = sig
    return (s2, t2, s1, t1)


def tridiagonal_inertia(diag, off):
    """Exact inertia (pos, zero, neg) and pivots of a symmetric tridiagonal matrix."""
    n = len(diag)
    cur = list(diag)
    pivots = []
    pos = zero = neg = 0
    i = 0
    while i < n:
        if cur[i] != 0:
            pivots.append(cur[i])
            if cur[i] > 0:
                pos += 1
            else:
                neg += 1
            if i + 1 < n:
                cur[i + 1] -= (off[i] * off[i]) / cur[i]
            i += 1
        else:
            if i + 1 < n and off[i] != 0:
                pivots.append((Fraction(0), off[i]))
                pos += 1
                neg += 1
                i += 2
            else:
                pivots.append(Fraction(0))
                zero += 1
                i += 1
    return (pos, zero, neg), pivots


def reduced_pencil_inertia(t1, s1, t2, s2):
    """Exact inertia of T(0; t1, s1, t2, s2); None represents +infinity."""
    a1 = Fraction(0) if t1 is None else Fraction(2, t1)
    b1 = Fraction(0) if s1 is None else Fraction(1, s1)
    a2 = Fraction(0) if t2 is None else Fraction(2, t2)
    b2 = Fraction(0) if s2 is None else Fraction(1, s2)
    diag = [1 - a1 - b1, -1 - b1 - a2, 1 - a2 - b2, 1 - b2]
    off = [b1, a2, b2]
    return tridiagonal_inertia(diag, off)


def full_distance_matrix(t1, s1, t2, s2):
    """Construct the exact n x n distance matrix D(G) of G(0^t1 1^s1 0^t2 1^s2)."""
    bits = [0] * t1 + [1] * s1 + [0] * t2 + [1] * s2
    n = len(bits)
    D = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            # Distance depends on the later-created vertex j: 1 if dominating, 2 if isolated.
            d = 1.0 if bits[j] == 1 else 2.0
            D[i, j] = D[j, i] = d
    return D


def compute_alexander_dual(minimal):
    """Compute all maximal avoiding boxes in (Z>=1 u {+inf})^4."""
    INF = 10**12
    boxes = [(INF, INF, INF, INF)]
    for m in minimal:
        new_boxes = []
        for b in boxes:
            if all(b[k] >= m[k] for k in range(4)):
                for k in range(4):
                    if m[k] > 1:
                        nb = list(b)
                        nb[k] = min(nb[k], m[k] - 1)
                        new_boxes.append(tuple(nb))
            else:
                new_boxes.append(b)
        pruned = []
        for i, b in enumerate(new_boxes):
            if not any(
                i != j and all(b[k] <= new_boxes[j][k] for k in range(4))
                for j in range(len(new_boxes))
            ):
                if b not in pruned:
                    pruned.append(b)
        boxes = pruned
    return sorted(
        (tuple(None if x == INF else x for x in b) for b in boxes),
        key=lambda t: tuple(INF if x is None else x for x in t),
    )


def verify_all():
    # 1. Check reversal invariance and antichain property of MINIMAL_15
    assert set(MINIMAL_15) == {reversal(m) for m in MINIMAL_15}
    for i, a in enumerate(MINIMAL_15):
        for j, b in enumerate(MINIMAL_15):
            if i != j:
                assert not all(a[k] <= b[k] for k in range(4)), f"Not antichain: {a} <= {b}"

    # 2. Check all 15 minimal signatures have ip == 2 and all immediate predecessors have ip == 1
    for m in MINIMAL_15:
        inert, _ = reduced_pencil_inertia(*m)
        assert inert == (2, 0, 2), f"Expected (2,0,2) at {m}, got {inert}"
        for k in range(4):
            if m[k] > 1:
                pred = list(m)
                pred[k] -= 1
                p_inert, _ = reduced_pencil_inertia(*pred)
                assert p_inert[0] == 1, f"Predecessor {pred} of {m} has ip={p_inert[0]}"

    # 3. Verify Alexander dual matches MAXIMAL_BOXES_6 and their reversals (11 boxes total)
    expected_11 = sorted(
        set(MAXIMAL_BOXES_6) | {reversal(b) for b in MAXIMAL_BOXES_6},
        key=lambda t: tuple(10**9 if x is None else x for x in t),
    )
    computed_11 = sorted(
        compute_alexander_dual(MINIMAL_15),
        key=lambda t: tuple(10**9 if x is None else x for x in t),
    )
    assert computed_11 == expected_11, f"Dual mismatch: {computed_11} != {expected_11}"
    assert len(expected_11) == 11

    # 4. Verify exact inertia at all 6 maximal limiting points (and verify reversal preserves ip)
    expected_pivots = {
        (1, 1, 1, 8): ((1, 1, 2), [Fraction(-2), Fraction(-7, 2), Fraction(1, 56), Fraction(0)]),
        (1, 2, 1, 6): ((1, 1, 2), [Fraction(-3, 2), Fraction(-10, 3), Fraction(1, 30), Fraction(0)]),
        (1, 4, 1, 5): ((1, 1, 2), [Fraction(-5, 4), Fraction(-16, 5), Fraction(1, 20), Fraction(0)]),
        (2, None, 1, 4): ((1, 2, 1), [Fraction(0), Fraction(-3), Fraction(1, 12), Fraction(0)]),
        (2, None, 2, 3): ((1, 2, 1), [Fraction(0), Fraction(-2), Fraction(1, 6), Fraction(0)]),
        (2, None, None, 2): ((1, 2, 1), [Fraction(0), Fraction(-1), Fraction(1, 2), Fraction(0)]),
    }
    for b, (exp_inert, exp_piv) in expected_pivots.items():
        inert, piv = reduced_pencil_inertia(*b)
        assert inert == exp_inert, f"Inertia mismatch at {b}: {inert} != {exp_inert}"
        assert piv == exp_piv, f"Pivots mismatch at {b}: {piv} != {exp_piv}"
        # Check finite realizations along infinite rays
        if None in b:
            for M in (1, 10, 1000, 10**6):
                fin = tuple(M if x is None else x for x in b)
                assert reduced_pencil_inertia(*fin)[0][0] == 1
                assert reduced_pencil_inertia(*reversal(fin))[0][0] == 1

    # 5. Cross-check directly against full n x n distance matrix eigenvalues for all signatures with sum <= 14
    checked = 0
    for t1 in range(1, 11):
        for s1 in range(1, 12 - t1):
            for t2 in range(1, 13 - t1 - s1):
                for s2 in range(1, 15 - t1 - s1 - t2):
                    sig = (t1, s1, t2, s2)
                    D = full_distance_matrix(*sig)
                    evals = np.linalg.eigvalsh(D)
                    ip_full = int(np.sum(evals > 1e-9))
                    ip_red = reduced_pencil_inertia(*sig)[0][0]
                    assert ip_full == ip_red, f"Full vs reduced mismatch at {sig}: {ip_full} != {ip_red}"
                    dom = any(all(sig[k] >= m[k] for k in range(4)) for m in MINIMAL_15)
                    assert (ip_full >= 2) == dom, f"Theorem mismatch at {sig}"
                    checked += 1

    print(
        f"ALL CHECKS PASSED: 15 minimal signatures, 11 maximal avoiding boxes "
        f"(6 up to reversal), exact limiting pivots, and {checked} full-matrix cross-checks."
    )


if __name__ == "__main__":
    verify_all()
