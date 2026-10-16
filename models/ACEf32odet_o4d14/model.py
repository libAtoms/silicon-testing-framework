# ace-jax model for the silicon testing framework (py3 port) with the elastic fits' internal relaxation converged
# to fmax 1e-3 eV/A (SI_TESTS_ELASTIC_FMAX; the protocol's default is ASE's 0.05, loose enough that L-BFGS and
# ODE12r give C44 ~1 tolerance apart), optimiser ode12r, evaluated in float32.
# /storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d14/model.npz
import os
os.environ["SI_TESTS_ELASTIC_FMAX"] = "1e-3"
os.environ["SI_TESTS_OPTIMIZER"] = "ode12r"
import jax
jax.config.update("jax_enable_x64", True)
import numpy as np
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d14/model.npz", skin=0.0, dtype=np.float32)
no_checkpoint = True
name = "ACEf32odet_o4d14"
