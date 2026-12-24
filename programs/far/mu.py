"""The function mu(s) of Theorem 4.1 (part4_far_from_J.md).

It is continuous and linear in s^2 between the nodes S. M holds its values there.
"""

from fractions import Fraction as Q
import numpy as np
S = [Q(x) for x in ('0', '0.1', '0.2', '0.25', '0.3', '0.35', '0.4', '0.45', '0.5', '0.55', '0.6', '0.64',
    '0.67', '0.7', '0.73', '0.76', '0.79', '0.82', '0.85', '0.88')]
M = [Q(x) for x in ('1.003', '1.005', '1.0065', '1.0145', '1.0295', '1.058', '1.0895', '1.1245', '1.162',
    '1.2055', '1.2505', '1.294', '1.329', '1.3695', '1.415', '1.463', '1.519', '1.584', '1.67', '1.78')]
SF = np.array([float(x) for x in S])
MF = np.array([float(x) for x in M])


def mu(s):
    return np.interp(np.asarray(s) ** 2, SF ** 2, MF)
