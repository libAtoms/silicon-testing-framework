# ace-jax model for the silicon testing framework (py3 port) with the relaxations' Armijo line search off
# (SI_TESTS_USE_ARMIJO=0: PreconLBFGS steps on forces alone; share/utilities.armijo_kw).  ACEna_* (float64) and
# ACEf32na_* (float32) are relaxed the same way, so their QoI difference is the evaluation precision alone.
# /storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d12/model.npz
import os
os.environ["SI_TESTS_USE_ARMIJO"] = "0"
import jax
jax.config.update("jax_enable_x64", True)
import numpy as np
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d12/model.npz", skin=0.0, dtype=np.float32)
no_checkpoint = True
name = "ACEf32na_o4d12"
