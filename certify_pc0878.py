"""Offline exact coefficient checks and independent numerical regression for PC-878."""

from fractions import Fraction as Q
from math import prod

import numpy as np
from scipy.special import j1, roots_genlaguerre, roots_legendre, spherical_jn
from scipy.spatial.distance import pdist
from scipy.spatial.transform import Rotation

nodes, weights = roots_legendre(12)
mixture = ((nodes + 1) / 2, weights / 2)


def require(condition):
    if not condition:
        raise ArithmeticError('certificate failed')


def moment(transverse, axial):
    def odd(count):
        return prod(range(1, 2 * count + 1, 2))

    return Q(odd(transverse) * odd(axial), odd(transverse + axial + 1))


def exact_checks():
    for degree, denominators in enumerate(((1,), (3, 3), (5, 15, 5), (7, 35, 35, 7))):
        for index, denominator in enumerate(denominators):
            require(moment(index, degree - index) == Q(1, denominator))
    expected = {
        'triangle': (Q(49, 1600), Q(39, 1540), Q(2993, 123200)),
        'pair': (Q(563, 6160), Q(83, 1540), Q(6, 77)),
    }
    scale = Q(1, 2)
    heat = moment(1, 0) / 2
    heat_curve = moment(2, 0) / 12
    trans = 3 * moment(1, 1) / 2
    axial = 3 * moment(0, 2) / 2
    trans_curve = 3 * moment(2, 1) / 12
    axial_curve = 3 * moment(0, 3) / 12
    lower = 1 - scale * (axial + 3 * moment(0, 2) / 12)
    upper = 1 / (1 - scale * heat)
    require((lower, upper) == (Q(33, 40), Q(12, 11)))
    axial_error = 3 * moment(0, 3) / 24 + max(axial_curve, 3 * moment(1, 2) / 4)
    require(axial_error == Q(3, 56))
    for label, slope, curve in [
        ('triangle', lower * (heat - scale * heat_curve) - trans, trans_curve + upper * heat_curve),
        ('pair', axial - scale * axial_error - upper * heat, axial_curve + upper * heat_curve),
    ]:
        margin = slope - scale * curve / 2
        require((slope, curve, margin) == expected[label] and margin > 0)
        print(label, 'slope/A >=', slope, 'curvature/B <=', curve, 'margin >=', margin)
    for dimension in (1, 2):
        fraction = Q(dimension, dimension + 1)
        require(fraction * (1 + Q(1, dimension)) == 1)
    print('Exact coefficient checks PASS')


def discrete(model, split, points, weights):
    if len(points) > 1 and pdist(points).max() > split + 1e-12:
        raise ValueError('diameter violation')
    delta = points[:, None] - points[None, :]
    square = np.sum(delta**2, axis=-1)[..., None]
    axial = delta[..., 2, None]
    if model == 'DP':
        nodes, quadrature = mixture
    else:
        nodes, quadrature = np.ones(1), np.ones(1)
    scale = nodes**2 / 4
    gaussian = np.exp(-scale * square)
    loss = -np.expm1(-scale * split**2) - 2 * np.exp(-scale * split**2) * np.sinh(scale * split * axial)**2
    heat = (6 * scale - 4 * scale**2 * square) * gaussian
    return 6 * (weights @ ((gaussian * loss) @ quadrature) @ weights) / (
        split**2 * (weights @ (heat @ quadrature) @ weights))


def continuous(model, split, order):
    radial, measure = roots_genlaguerre(order, 1.5 if model == 'CSL' else .5)
    cosine, angular = roots_legendre(order)
    radius = np.sqrt(radial)[:, None]
    phase = radius * split / 2
    azimuth = np.arange(2 * order) * np.pi / order
    forms = {'shell': spherical_jn(0, phase), 'ball': 3 * spherical_jn(1, phase) / phase}
    for name, normal in [('disk_xy', cosine), ('disk_xz', np.sqrt(1 - cosine**2)[:, None] * np.cos(azimuth))]:
        argument = phase[..., None] * np.sqrt(1 - normal.reshape(order, -1)**2)
        forms[name] = np.sqrt(np.mean((2 * j1(argument) / argument)**2, axis=-1))
    observable = 3 * cosine**2 * np.sinc(phase * cosine / np.pi)**2
    results = {}
    for name, form in forms.items():
        weight = measure[:, None] * angular * form**2
        results[name] = np.sum(weight * observable) / weight.sum()
    return np.array(list(results.values()))


def regression(model, split, reference):
    random = np.random.default_rng(8782026)

    def evaluate(points, masses=None, fraction=1.):
        if masses is None:
            masses = np.full(len(points), 1 / len(points))
        width = pdist(points).max() if len(points) > 1 else 1
        return discrete(model, split, points * (fraction * split / width), masses)

    pair = np.array([[0., 0., 0.], [0., 0., 1.]])
    triangle = np.array([[0., 0., 0.], [1., 0., 0.], [.5, np.sqrt(.75), 0.]])
    tetra = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    low, high = evaluate(pair), evaluate(triangle)
    np.testing.assert_allclose([low, high], reference, rtol=0, atol=5.1e-11)
    print(f'{model} L=d={split:.10f}  pair={low:.10f}  triangle={high:.10f}')

    def check(label, values):
        values = np.asarray(values)
        valid = (low - 2e-12 <= values) & (values <= high + 2e-12)
        if not valid.all():
            raise ArithmeticError(f'{label}: {values[~valid]}')
        print(f'  {label}: {values.size} in [{values.min():.10f}, {values.max():.10f}]')

    require(low < evaluate(np.zeros((1, 3))) < high)
    rotations = Rotation.random(100, random_state=random).as_matrix()
    check('tetrahedron', [evaluate(tetra @ rotation) for rotation in rotations])
    check('octahedron', [evaluate(np.vstack([np.eye(3), -np.eye(3)]))])
    tilts = Rotation.from_euler('y', np.linspace(0, 90, 181)[:, None], degrees=True).as_matrix()
    for label, shape in [('pair', pair), ('triangle', triangle)]:
        check(label + ' tilts', [evaluate(shape @ rotation) for rotation in tilts])
    bodies = continuous(model, split, 32)
    np.testing.assert_allclose(bodies, continuous(model, split, 16), rtol=0, atol=2e-13)
    for name, value in zip(('shell', 'ball', 'disk perpendicular', 'disk parallel'), bodies):
        check(name, [value])
    check('clouds', [evaluate(random.normal(size=(count, 3)),
                              random.dirichlet(np.full(count, .4)), fraction)
                     for count in range(4, 21)
                     for fraction in [1.] * 50 + list(random.uniform(size=50))])


if __name__ == '__main__':
    exact_checks()
    regression('CSL', .375, (.9603231268, .9980365885))
    regression('CSL', 1 / np.sqrt(7), (.9597143676, .9980052137))
    regression('DP', .4375, (.9677085386, .9984063770))
    regression('DP', 1 / np.sqrt(5), (.9663133983, .9983347861))
    print('Regression PASS: 0 violations (numerical checks, not proof)')
