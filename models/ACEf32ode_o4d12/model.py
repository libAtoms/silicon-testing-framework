# ace-jax model for the silicon testing framework (py3 port), relaxed by ODE12r (SI_TESTS_OPTIMIZER=ode12r,
# share/force_only_opt.py): the preconditioned gradient flow with adaptive step control, forces only -- no
# energy line search.  ACEode_* (float64) and ACEf32ode_* (float32) are relaxed the same way, so their QoI
# difference is the evaluation precision alone.  Unconverged relaxations raise (10x the step budget).
# /storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d12/model.npz
import os
os.environ["SI_TESTS_OPTIMIZER"] = "ode12r"
import jax
jax.config.update("jax_enable_x64", True)
import numpy as np
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d12/model.npz", skin=0.0, dtype=np.float32)
no_checkpoint = True
name = "ACEf32ode_o4d12"
