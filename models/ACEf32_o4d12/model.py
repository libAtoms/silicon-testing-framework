# ace-jax model for the silicon testing framework (py3 port), evaluated in float32 (fitted in float64):
# /storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d12/model.npz -- the fp32 twin of ACE_o4d12
# (ace-jax jax-fp32 branch: the file is read and made lean in float64, then the evaluation model is cast)
import jax
jax.config.update("jax_enable_x64", True)
import numpy as np
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d12/model.npz", skin=0.0,
                           dtype=np.float32)
no_checkpoint = True
name = "ACEf32_o4d12"
