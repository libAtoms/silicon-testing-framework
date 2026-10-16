# ace-jax o4d16 through bench/fp32/mixed_calc.MixedACE, mode "f32acc" (float32 site basis; readout and total
# accumulated in float32: the control), with the framework's own
# relaxations (Armijo on): does float64 accumulation rescue the line searches plain float32 failed?
import sys
sys.path.insert(0, "/home/eng/essswb/projects/ace-jax/.worktrees/jax-fp32/bench/fp32")
from mixed_calc import MixedACE
calculator = MixedACE("/storage/eng/essswb/projects/ace-jax/runs/accuracy_cost/ace/o4d16/model.npz", mode="f32acc")
no_checkpoint = True
name = "ACEmixc_o4d16"
