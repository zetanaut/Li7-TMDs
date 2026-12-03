"""Read two neighboring vector dashes per ordinate in arXiv:2603.15224v1, Fig. 4."""
import argparse
import hashlib
import json
from pathlib import Path
import fitz


def measure(path):
    document = fitz.open(path)
    drawings = document[6].get_drawings()
    # Left frames at k_T^2=0 and 1; points are PDF coordinates from the top.
    column = 113.08976 + (307.74661 - 113.08976) * .45**2
    def ordinate(zero, points_per_unit):
        dashes = []
        for stroke in drawings:
            color, rect = stroke.get('color'), stroke['rect']
            if color and color[2] > .8 and color[0] < .2 and abs(rect.y0-zero)<5 and rect.width<1:
                dashes.append(((rect.x0+rect.x1)/2, (rect.y0+rect.y1)/2))
        left = max(p for p in dashes if p[0] <= column)
        right = min(p for p in dashes if p[0] >= column)
        y = left[1] + (right[1]-left[1])*(column-left[0])/(right[0]-left[0])
        # Half a PDF point covers stroke and axis calibration; include bracket variation.
        return (zero-y)/points_per_unit, (.5+abs(right[1]-left[1]))/points_per_unit
    f, ef = ordinate(186.605, (186.605-166.02)/2)
    ll, ell = ordinate(349.372, (366.37-349.372)/2)
    corners = [(ll+s*ell)/(f+t*ef) for s in (-1,1) for t in (-1,1)]
    return dict(source='arXiv:2603.15224v1',sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                x_deuteron=.1, per_nucleon_x=.2, k_GeV=.45, Q_GeV=2, replica=60,
                xf1=f, xf1_reading_error=ef, xf1LL=ll, xf1LL_reading_error=ell,
                ratio=ll/f, reading_interval=[min(corners),max(corners)])


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paper',type=Path)
    print(json.dumps(measure(parser.parse_args().paper),indent=2))
