"""Order 11: any two graphs with at most 11 edges that are not isomorphic have different names (Lemma 3.3, one level further).

    python names_11.py

The names and the proof by counting are those of ../order10/names.py. Here they are run up to 11 edges.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'order10'))
from names import prove

if __name__ == '__main__':
    prove(11)
    print('LEMMA N HOLDS UP TO 11 EDGES')
