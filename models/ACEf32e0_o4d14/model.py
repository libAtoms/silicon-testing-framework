# ace-jax model for the silicon testing framework (py3 port), evaluated in float32 (fitted in float64) with
# energies referenced to E0 (energy_reference="E0": site energies without the isolated-atom energy, ~37x smaller
# here, so float32 resolves energy differences finely enough for the relaxations' Armijo line searches; every QoI
# is an energy difference at fixed composition, so none changes):
# /storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d14/model.npz -- the twin of ACE_o4d14 and ACEf32_o4d14
import jax
jax.config.update("jax_enable_x64", True)
import numpy as np
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d14/model.npz", skin=0.0,
                           dtype=np.float32, energy_reference="E0")
no_checkpoint = True
name = "ACEf32e0_o4d14"
