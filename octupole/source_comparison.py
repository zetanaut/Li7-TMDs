"""Compare the restricted operator and BCR08 to archived figure ordinates."""
import csv
import shutil
from pathlib import Path
import numpy as np
from central_pauli import CentralPauli,M
from phase2.production import MODEL
from phase2 import source_checks

OUT=Path("octupole/source_comparison")
def main():
    OUT.mkdir(exist_ok=True)
    shutil.copyfile("results/phase2/source_figure_points.csv",OUT/"source_figure_points.csv")
    source_checks.OUT=OUT
    source_checks.check()
    with (OUT/"source_checks.csv").open() as f:
        rows=list(csv.DictReader(f))
    for select,count in [(lambda r:r["source"]=="BCR08",22),
                         (lambda r:r["source"]=="PVGlue24" and "g1V" not in r["ordinate"],2)]:
        assert sum(r["within_5pct_or_digitization"]=="True" for r in rows if select(r))==count
    with open("results/phase2_recovery/journal_fig3.csv") as f:
        rows=list(csv.DictReader(f))
    for r in rows:
        x,t=float(r["xN"]),float(r["t"])
        p=np.sqrt(t)
        a=CentralPauli(mass_order=96)(np.array([x]),np.array([p+0j]),MODEL,1)[0,1]
        v={"xf":x*a[0,0],"x_p_over_M_FS":-x*a[0,2],"x_p_over_M_h1":2*x*a[3,1]}[r["ordinate"]]
        np.testing.assert_allclose(v,float(r["tree_or_table"]),rtol=2e-12)
        r["replayed_cP_zero"]=v
        assert abs(v-float(r["journal"]))<=float(r["vertical_allowance"])+.05*abs(float(r["journal"]))
    with (OUT/"restricted_comparison.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print("Restricted Fig. 3: 30/30. BCR08: 22/22. Full two-vertex tables: 2/40 (excluded).")
if __name__=="__main__":
    main()
