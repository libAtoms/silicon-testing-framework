# GAP-18 (Bartok et al. PRX 2018) for validating the py3 port against models/GAP's stored results.
import os
from quippy.potential import Potential
_d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'GAP')
if os.path.exists(os.path.join(_d, 'gp_iter6_sparse9k.xml.sparseX.GAP_2017_6_17_60_4_3_56_1651.bz2')):
    os.system('cd %s && bunzip2 -k gp_iter6_sparse9k.xml.sparseX.GAP_2017_6_17_60_4_3_56_1651.bz2' % _d)
_cwd = os.getcwd(); os.chdir(_d)
try:
    # quippy-ase takes the string as args_str (init_args= falls into **kwargs and is ignored); the
    # label selects the file's one Potential element, Sum(IP Glue, IP GAP) -- GAP-18 with its glue
    calculator = Potential(args_str='Potential xml_label="GAP_2017_6_17_60_4_3_56_165"', param_filename='gp_iter6_sparse9k.xml')
finally:
    os.chdir(_cwd)
no_checkpoint = True
name = 'GAP18_py3'
