"""Optimiser choice for the relaxations ($SI_TESTS_OPTIMIZER), for evaluators whose energies are too noisy for
an energy line search (float32 ML potentials) while their forces are fine.  Default "lbfgs" is the framework's
protocol, PreconLBFGS with its Armijo line search (SI_TESTS_USE_ARMIJO=0 turns the line search off).  The
force-only alternatives keep a convergence argument without comparing energies:

  ode12r   ASE's ODE12r: the preconditioned gradient flow dx/dt = P^-1 F by an adaptive Euler/Heun pair; the
           step-size control on the residual replaces the line search
  rk45     the same flow by scipy.integrate.solve_ivp (RK45, Dormand-Prince 5(4)), stopped by a max-force event
  dop853   likewise, DOP853 (8th order)
  krylov   scipy.optimize.root(method="krylov"): Newton-Krylov on F(x) = 0, Jacobian-vector products by
           finite differences of the forces (converges to any stationary point; recorded, not prevented)

The alternatives get SI_TESTS_STEPS_FACTOR (default 10) times the caller's step budget -- the framework's
budgets are sized for L-BFGS -- and raise when they stop unconverged: ASE's Optimizer.run returns False then,
and a test would carry on with an unrelaxed structure.
"""
import os

import numpy as np


def armijo_kw():
    """PreconLBFGS's use_armijo from $SI_TESTS_USE_ARMIJO ("0": off; default on, the framework's protocol)."""
    return {} if os.environ.get("SI_TESTS_USE_ARMIJO", "1") != "0" else {"use_armijo": False}


def elastic_run_kw():
    """matscipy fit_elastic_constants' optimizer.run() arguments: fmax from $SI_TESTS_ELASTIC_FMAX, else none
    (ASE's default 0.05 eV/A, the framework's protocol).  Relaxed-ion C44 needs the internal relaxation
    converged: at 0.05 L-BFGS and ODE12r stop at residuals far enough apart to move C44 by ~1 tolerance."""
    v = os.environ.get("SI_TESTS_ELASTIC_FMAX")
    return {} if not v else {"fmax": float(v)}


def _factor():
    return float(os.environ.get("SI_TESTS_STEPS_FACTOR", "10"))


def _fmax_of(f):
    return float(np.sqrt((np.asarray(f).reshape(-1, 3) ** 2).sum(axis=1)).max())


class _Strict:
    """An ASE optimiser whose run() raises unless converged, with a scaled step budget."""

    def __init__(self, opt):
        self.opt = opt

    def attach(self, *args, **kwargs):
        return self.opt.attach(*args, **kwargs)

    def run(self, fmax=0.05, steps=None, **kwargs):
        steps = 100000 if steps is None else int(steps * _factor())
        if not self.opt.run(fmax=fmax, steps=steps):
            raise RuntimeError(f"{type(self.opt).__name__}: not converged to fmax {fmax} in {steps} steps")
        return True


class FlowOptimizer:
    """The preconditioned gradient flow integrated by scipy.integrate.solve_ivp to a max-force event."""

    def __init__(self, atoms, precon=None, method="RK45", logfile=None, **kwargs):
        self.atoms, self.precon, self.method, self.observers = atoms, precon, method, []

    def attach(self, function, interval=1, *args, **kwargs):
        self.observers.append((function, args, kwargs))

    def run(self, fmax=0.05, steps=None):
        from scipy.integrate import solve_ivp
        atoms = self.atoms
        x0 = atoms.get_positions().ravel()
        if self.precon is not None:
            self.precon.make_precon(atoms)
        maxfev = int((1000 if steps is None else steps) * _factor() * 12)    # RK45: ~6 evaluations a step
        cache, nfev = {}, [0]

        def forces(x):
            k = x.tobytes()
            if k not in cache:
                nfev[0] += 1
                if nfev[0] > maxfev:
                    raise RuntimeError(f"FlowOptimizer({self.method}): {maxfev} force evaluations, not converged")
                atoms.set_positions(x.reshape(-1, 3))
                cache.clear()
                cache[k] = atoms.get_forces().ravel().copy()
            return cache[k]

        def rhs(t, x):
            f = forces(x)
            return self.precon.solve(f) if self.precon is not None else f

        def converged(t, x):
            return _fmax_of(forces(x)) - fmax
        converged.terminal, converged.direction = True, -1
        if _fmax_of(forces(x0)) <= fmax:
            return True
        sol = solve_ivp(rhs, (0.0, 1e6), x0, method=self.method, events=converged, rtol=1e-2, atol=1e-4)
        if sol.status != 1:
            raise RuntimeError(f"FlowOptimizer({self.method}): {sol.message}")
        atoms.set_positions(sol.y_events[0][-1].reshape(-1, 3))
        for f, a, k in self.observers:
            f(*a, **k)
        print(f"FlowOptimizer({self.method}): converged, {nfev[0]} force evaluations, fmax {_fmax_of(atoms.get_forces()):.2e}")
        return True


class KrylovOptimizer:
    """Newton-Krylov on F(x) = 0 (scipy.optimize.root, method "krylov")."""

    def __init__(self, atoms, precon=None, logfile=None, **kwargs):
        self.atoms, self.observers = atoms, []

    def attach(self, function, interval=1, *args, **kwargs):
        self.observers.append((function, args, kwargs))

    def run(self, fmax=0.05, steps=None):
        from scipy.optimize import root
        atoms = self.atoms

        def resid(x):
            atoms.set_positions(x.reshape(-1, 3))
            return -atoms.get_forces().ravel()
        maxiter = int((1000 if steps is None else steps) * _factor())
        x0 = atoms.get_positions().ravel()
        if _fmax_of(resid(x0)) <= fmax:
            return True
        sol = root(resid, x0, method="krylov", options={"fatol": fmax / np.sqrt(3.0), "maxiter": maxiter})
        atoms.set_positions(sol.x.reshape(-1, 3))
        fm = _fmax_of(atoms.get_forces())
        if fm > fmax:
            raise RuntimeError(f"KrylovOptimizer: not converged (fmax {fm:.2e}): {sol.message}")
        for f, a, k in self.observers:
            f(*a, **k)
        print(f"KrylovOptimizer: converged, nit {sol.nit if hasattr(sol, 'nit') else '?'}, fmax {fm:.2e}")
        return True


def make_optimizer(atoms, precon=None, **kwargs):
    """The relaxation optimiser $SI_TESTS_OPTIMIZER names (default "lbfgs": PreconLBFGS, the protocol)."""
    name = os.environ.get("SI_TESTS_OPTIMIZER", "lbfgs")
    if name != "lbfgs":
        kwargs.pop("use_armijo", None)          # a PreconLBFGS argument some tests pass directly
    if name == "lbfgs":
        from ase.optimize.precon.lbfgs import PreconLBFGS
        return PreconLBFGS(atoms, precon=precon, **{**armijo_kw(), **kwargs})
    if name == "ode12r":
        from ase.optimize.ode import ODE12r
        return _Strict(ODE12r(atoms, precon=precon, **kwargs))
    if name in ("rk45", "dop853"):
        return FlowOptimizer(atoms, precon=precon, method=name.upper(), **kwargs)
    if name == "krylov":
        return KrylovOptimizer(atoms, precon=precon, **kwargs)
    raise ValueError(f"SI_TESTS_OPTIMIZER: unknown optimiser {name!r}")
