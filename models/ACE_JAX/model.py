# An ace-jax model (ACEModel .npz or PACE .yace) for the silicon testing framework, py3 port.
# ACEJAX_SI_MODEL: the model file; ACEJAX_SI_NAME: the name used in output files.
import os
import jax
jax.config.update("jax_enable_x64", True)
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator(os.environ["ACEJAX_SI_MODEL"], skin=0.0)
no_checkpoint = True
name = os.environ.get("ACEJAX_SI_NAME", "ACE_JAX")
