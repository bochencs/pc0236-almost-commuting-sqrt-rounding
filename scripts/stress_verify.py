"""Independent rounding and total-sum checks in real Pauli coordinates."""
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import brentq


rng = np.random.default_rng(2361701)
pauli = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])
basis = np.array([[np.kron(left, right) for right in pauli] for left in pauli])
counts = Counter()
maxima = defaultdict(float)


def matrix(coeff):
    return np.einsum('...ij,ijab->...ab', coeff, basis)


def norm(operator):
    return np.max(abs(np.linalg.eigvalsh(operator)), axis=-1)


def unit(vector):
    return vector / np.linalg.norm(vector)


def pivot(coeff):
    field, block = coeff[1:, 0], coeff[1:, 1:]
    if not block.any():
        return np.linalg.norm(field), field, np.array([0., 0., 1.])
    scale = np.linalg.norm(coeff[1:])
    values, axes = np.linalg.eigh((block.T @ block) / scale**2)
    gap = values[-1] - values
    linear = axes.T @ block.T @ field / scale**2
    top = gap < 2e-15
    point = np.divide(linear, gap, where=~top, out=np.zeros(3))
    if np.linalg.norm(linear[top]) < 2e-15 and point @ point <= 1:
        point[-1] = np.sqrt(1 - point @ point)
        shift = 0.
    else:
        def secular(shift):
            return np.linalg.norm(linear / (gap + shift)) - 1
        shift = brentq(secular, 1e-100, 2., xtol=1e-100, maxiter=256)
        point = unit(linear / (gap + shift))
    result = field + block @ axes @ point
    dual = field @ field + scale**2 * (values[-1] + shift + linear @ point)
    assert abs(result @ result - dual) < 2e-12 * scale**2
    return np.linalg.norm(result), result, axes @ point


@mp.workdps(60)
def revisit(pivot_coeff, state, outside):
    def spin(vector):
        first, second, third = vector
        return mp.matrix([[third, first-1j*second], [first+1j*second, -third]])

    def lift(coeff, swap):
        result = mp.zeros(8)
        for row, col in np.ndindex(4, 4):
            block = np.kron(basis[row, col], np.eye(2))
            if swap:
                block = block.reshape((2,)*6).transpose(0, 2, 1, 3, 5, 4).reshape(8, 8)
            result += mp.mpf(coeff[row, col]) * mp.matrix(block.tolist())
        return result

    def bracket_norm(left, right):
        return max(abs(value) for value in mp.eighe(1j*(left*right-right*left), eigvals_only=True))

    direction = mp.matrix(state.tolist())
    compressed = mp.matrix(pivot_coeff.tolist())[1:, :] * mp.matrix([1, *list(direction/mp.norm(direction))])
    axis = spin(compressed)
    common = mp.zeros(8)
    for row, col in np.ndindex(2, 2):
        common[4*row:4*row+4, 4*col:4*col+4] = axis[row, col]*mp.eye(4)
    other = lift(outside, True)
    ratio = bracket_norm(common, other) / bracket_norm(lift(pivot_coeff, False), other)
    assert ratio <= 1 + mp.mpf('1e-48')
    print('60-digit compressed / full pair commutator:', mp.nstr(ratio, 35))


def commutators(local, pairs):
    operators = matrix(local)
    first = np.kron(operators, np.eye(2))
    second = first.reshape(-1, 2, 2, 2, 2, 2, 2).transpose(0, 1, 3, 2, 4, 6, 5).reshape(-1, 8, 8)
    product = first[pairs[:, 0]] @ second[pairs[:, 1]]
    return norm(1j * (product - product.conj().swapaxes(-1, -2))).max()


def check_ratio(key, error, limit):
    assert error <= limit + 3e-13, (key, error, limit, counts)
    if limit > 1e-11:
        maxima[key] = max(maxima[key], error / limit)


def audit(terms, family):
    counts[family] += 1
    incident = defaultdict(list)
    groups, original = [], []
    for index, (sites, group, coeff) in enumerate(terms):
        groups.append(group)
        original.append(coeff)
        for end, site in enumerate(sites):
            incident[site].append((index, end))
    original = np.array(original)
    rounded = original.copy()
    shared = []
    delta = 0.
    for entries in incident.values():
        pairs = np.array([(left, right) for left, right in combinations(range(len(entries)), 2)
                          if groups[entries[left][0]] != groups[entries[right][0]]])
        if not len(pairs):
            continue
        local = np.array([original[index].T if end else original[index] for index, end in entries])
        delta = max(delta, commutators(local, pairs))
        shared.append((entries, local, pairs))
    counts['tiny'] += delta < 1e-10
    for entries, local, pairs in shared:
        best = {}
        for (index, end), coeff in zip(entries, local):
            group = groups[index]
            strength, vector, state = pivot(coeff)
            if group not in best or strength > best[group][0]:
                best[group] = strength, vector, coeff, state
        leader, runner = sorted(best, key=lambda group: -best[group][0])[:2]
        largest, strong_axis = best[leader][:2]
        size, axis, pivot_coeff, state = best[runner]
        erase = size <= np.sqrt(delta / 3)
        counts['erase' if erase else 'pinch'] += 1
        if erase:
            projection = np.zeros((3, 3))
        else:
            projection = np.outer(unit(axis), unit(axis))
            check_ratio('angle', 2 * np.linalg.norm(np.cross(strong_axis, axis)), delta)
        for (index, end), coeff in zip(entries, local):
            group = groups[index]
            if erase and group == leader:
                continue
            target = rounded[index].T if end else rounded[index]
            target[1:] = projection @ target[1:]
            loss = np.zeros_like(coeff)
            loss[1:] = coeff[1:] - projection @ coeff[1:]
            error = norm(matrix(loss))
            check_ratio('site', error, np.sqrt(3 * delta))
            if erase:
                check_ratio('weak', error, 3 * size)
            elif group == runner:
                check_ratio('exception', error, delta / largest)
            else:
                if delta / (2 * size) > 1e-11 and error > (1 + 1e-8) * delta / (2 * size):
                    revisit(pivot_coeff, state, coeff)
                check_ratio('outside', error, delta / (2 * size))
    for entries, local, pairs in shared:
        after = np.array([rounded[index].T if end else rounded[index] for index, end in entries])
        residual = commutators(after, pairs)
        maxima['residual'] = max(maxima['residual'], residual)
        assert residual < 3e-13
    for coeffs in (original, rounded):
        assert norm(matrix(coeffs)).max() <= .5 + 1e-13
    errors = norm(matrix(original - rounded))
    limits = np.sqrt(3 * delta) * np.array([len(sites) for sites, group, coeff in terms])
    for error, limit in zip(errors, limits):
        check_ratio('term', error, limit)
    check_ratio('sum_triangle', sum(errors), sum(limits))
    if len(incident) <= 5:
        total = np.zeros((2**len(incident),) * 2, complex)
        for (sites, group, coeff), diff in zip(terms, original - rounded):
            order = list(sites) + sorted(set(incident) - set(sites))
            dims = len(order)
            block = matrix(diff) if len(sites) == 2 else np.einsum('i,iab->ab', diff[:, 0], pauli)
            lifted = np.kron(block, np.eye(2**(dims - len(sites))))
            perm = np.argsort(order)
            total += lifted.reshape([2] * (2*dims)).transpose(*perm, *(perm+dims)).reshape(total.shape)
        check_ratio('sum_direct', norm(total), sum(limits))
        counts['direct'] += 1


def generate(family, iteration):
    degree = 64 if family == 'star' and iteration % 40 == 0 else rng.integers(3, 10)
    if family == 'cycle':
        degree = rng.choice([3, 5, 7])
        edges = [(site, (site+1) % degree) for site in range(degree)]
    elif family == 'star':
        edges = [(0, site+1) for site in range(degree)]
    else:
        edges = [(0, 1), (0, 2), (1, 2)]
    if family == 'groups':
        edges += [(0, 1), (0, 2), (0, 2)]
    if family != 'degenerate':
        edges += [(0,), (1,)]
    axes = [unit(rng.normal(size=3)) for site in range(degree+1)]
    size = 10.**rng.uniform(-8, 0) if iteration % 2 else 1.
    tilt = 10.**rng.uniform(-10, -1)
    for sites in edges:
        coeff = rng.normal(size=(4, 4))
        coeff[0, 0] = 0
        if family in ('cycle', 'star'):
            coeff *= tilt
            coeff[1:, 0] += axes[sites[0]] * rng.uniform(-.2, .2)
            if len(sites) == 2:
                coeff[1:, 1:] += np.outer(axes[sites[0]], axes[sites[1]])
                coeff[0, 1:] += axes[sites[1]] * rng.uniform(-.2, .2)
        if family == 'degenerate':
            coeff *= 0 if iteration % 3 == 0 else 10.**rng.uniform(-13, -4)
            coeff[1:, 1:] += np.linalg.qr(rng.normal(size=(3, 3)))[0]
        if len(sites) == 1:
            coeff[:, 1:] = 0
        weight = 10.**rng.uniform(-9, 0) if family in ('skew', 'star') else 1.
        yield sites, sites, coeff * (.5 * weight * size / norm(matrix(coeff)))


@mp.workdps(60)
def boundaries():
    size = sp.symbols('size', positive=True)
    delta = 3 * size**2
    assert 3 * size == sp.sqrt(3 * delta) == delta / size
    scale = sp.symbols('scale', positive=True)
    assert sp.simplify(scale / (2 * sp.sqrt(2)) - sp.sqrt(scale**2 / 2) / 2) == 0
    for exponent in (0, 20, 50):
        weight = mp.mpf(10) ** -exponent
        left = np.zeros((4, 4))
        right = np.zeros_like(left)
        left[1, 1] = right[3, 3] = float(weight / 2)
        revisit(left, np.array([1., 0., 0.]), right)
    print('Exact symbolic branch and Pauli boundary identities: PASS')


def total_bound():
    identity, spin_x, spin_y, spin_z = pauli
    def product(*operators):
        result = 1.
        for operator in operators:
            result = np.kron(result, operator)
        return result

    first = product(spin_x, identity, identity)
    last = product(identity, identity, spin_z)
    middle = np.array([product(identity, axis, identity) for axis in pauli[1:]])
    probes = np.array([first @ middle, last @ middle])
    for scale in (1., .01, .0001):
        target = np.eye(8) + scale / 2 * (probes[0, 0] + probes[1, 2])
        differences, witnesses = [], []
        for direction in ([1., 0., 1.], [2., -3., 1.]):
            axis = np.einsum('i,ijk->jk', unit(direction), middle)
            comparison = np.eye(8) + (scale / 2) * (.7 * first - .4 * last) @ axis
            difference = target - comparison
            errors = np.einsum('abij,ji->ab', probes, difference).real / 8
            edge = np.argmax(np.linalg.norm(errors, axis=1))
            witness = np.einsum('i,ijk->jk', unit(errors[edge]), probes[edge])
            assert np.allclose(witness @ witness, np.eye(8))
            differences.append(difference)
            witnesses.append(witness)
        bridge = .37 * product(last, first)
        total = product(differences[0], np.eye(8)) + product(np.eye(8), differences[1]) - bridge
        states = [product(*[(np.eye(8) + sign * witness) / 8 for witness in witnesses])
                  for sign in (1, -1)]
        contrast = (states[0] - states[1]) / 2
        assert abs(np.trace(contrast @ bridge)) < 1e-14
        observed = np.trace(contrast @ total).real
        bound = 4 * np.sqrt(scale**2 / 2) / 4
        assert bound - 1e-14 <= observed <= norm(total) + 1e-14
    print('Total-sum bound: two triples, extra commuting edge, three scales: PASS')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    boundaries()
    total_bound()
    for family in ('cycle', 'star', 'groups', 'skew', 'degenerate', 'dense'):
        for iteration in range(1000):
            audit(list(generate(family, iteration)), family)
    print({key: int(value) for key, value in counts.items()})
    print({key: float(value) for key, value in maxima.items()})
    print('6000 Hamiltonians: PASS')
