#!/usr/bin/env bash
# Reproduce all 16 figures and the supplementary workbook (Tables S1-S32),
# then verify figures byte-for-byte and the workbook cell-by-cell.
set -euo pipefail
cd "$(dirname "$0")"
export ET_C1_REPRO="$(pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

for s in make_fig1 plot_fig2 plot_fig3 plot_fig4 plot_fig5 \
         plot_figS1to5 plot_figS6 plot_figS7 plot_figS8 plot_figS9 \
         plot_figS10 plot_figS11; do
  echo "== code/figures/$s.py"
  python "code/figures/$s.py"
done

echo "== code/tables/build_tables.py"
python code/tables/build_tables.py
echo "== code/tables/finalize_tables.py"
python code/tables/finalize_tables.py

echo "== verifying figure PNGs against expected_outputs/SHA256SUMS"
if command -v sha256sum >/dev/null 2>&1; then
  sha256sum -c expected_outputs/SHA256SUMS
else
  shasum -a 256 -c expected_outputs/SHA256SUMS
fi

echo "== verifying workbook cell-by-cell against expected_outputs/"
python - <<'EOF'
import openpyxl
ref = openpyxl.load_workbook('expected_outputs/ET_C1_Supplementary_Tables.xlsx')
new = openpyxl.load_workbook('repro_output/ET_C1_Supplementary_Tables.xlsx')
assert ref.sheetnames == new.sheetnames, 'sheet list differs'
bad = 0
for name in ref.sheetnames:
    rs, ns = ref[name], new[name]
    assert (rs.max_row, rs.max_column) == (ns.max_row, ns.max_column), name
    for r_row, n_row in zip(rs.iter_rows(), ns.iter_rows()):
        for rc, nc in zip(r_row, n_row):
            if rc.value != nc.value:
                bad += 1
                if bad <= 10:
                    print('DIFF', name, rc.coordinate, repr(rc.value), '->', repr(nc.value))
assert bad == 0, '%d cells differ' % bad
print('workbook: all cells identical across', len(ref.sheetnames), 'sheets')
EOF

echo "ALL CHECKS PASSED"
