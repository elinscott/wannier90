#!/usr/bin/env python3
"""Cross-check the energy centres of dually localised WFs (dlwf_gamma > 0)
against the Hamiltonian written with write_hr = .true.

Usage: python3 dlwf_hr_check.py seedname.wout seedname_hr.dat

The energy centre of WF n printed in the final state of seedname.wout must
equal Re H_nn(R=0) of seedname_hr.dat, which wannier90 builds through an
independent code path (hamiltonian_get_hr). This is sensitive to how the
outer-window eigenvalues are matched to u_matrix_opt; run it with an outer
window that starts above the lowest band (dis_win_min). The comparison is
limited by the 6 decimals printed in both files.
"""
import re
import sys


def main(wout, hr):
    final = open(wout).read().split('Final State')[-1]
    centres = [float(x) for x in re.findall(
        r'WF energy centre and spread\s+\d+\s+\(\s*(\S+)\s*\)', final)]
    if not centres:
        sys.exit('no energy centres in %s (dlwf_gamma > 0 needed)' % wout)
    lines = open(hr).read().splitlines()
    nrpts = int(lines[2])
    first = 3 + (nrpts + 14) // 15
    hnn = {}
    for line in lines[first:]:
        p = line.split()
        if len(p) == 7 and p[:3] == ['0', '0', '0'] and p[3] == p[4]:
            hnn[int(p[3])] = float(p[5])
    diff = max(abs(c - hnn[n + 1]) for n, c in enumerate(centres))
    print('max |energy centre - Re H_nn(R=0)| = %.2e eV over %d WFs' % (diff, len(centres)))
    return 0 if diff <= 2.0e-6 else 1


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:3]))
