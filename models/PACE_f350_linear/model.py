# ace-jax model for the silicon testing framework (py3 port): /storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/pace_ablation/linear_embed_f350/model.yace
import jax
jax.config.update("jax_enable_x64", True)
from ace_jax.calc.point import ACECalculator
calculator = ACECalculator("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/pace_ablation/linear_embed_f350/model.yace", skin=0.0)
no_checkpoint = True
name = "PACE_f350_linear"
