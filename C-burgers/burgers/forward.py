"""Person 1 (forward model and data). See INTERFACE.md."""


def solve(nu, nx=256, nt=2000, forcing=None):
    raise NotImplementedError


def at_points(nu, t, x, **kw):
    raise NotImplementedError
