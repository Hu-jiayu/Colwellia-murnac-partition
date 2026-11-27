"""Set recorded random seeds, then execute an unchanged upstream entry point."""
import os
import random
import runpy
import sys
import numpy as np

seed = int(sys.argv[1])
script = os.path.abspath(sys.argv[2])
random.seed(seed)
np.random.seed(seed)
sys.argv = [script] + sys.argv[3:]
sys.path.insert(0, os.path.dirname(script))
runpy.run_path(script, run_name='__main__')
