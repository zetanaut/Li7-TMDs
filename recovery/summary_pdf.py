"""Typeset the scientific summary in two letter-sized pages from its Markdown source."""
from pathlib import Path
from textwrap import wrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def main():
    root = Path('recovery')
    blocks = (root/'SCIENTIFIC_SUMMARY.md').read_text().strip().split('\n\n')
    split = next(i for i, block in enumerate(blocks) if block.startswith('Longitudinal Fermi'))
    with PdfPages('results/phase2_recovery/scientific_summary.pdf') as pdf:
        for number, body in enumerate([blocks[1:split], blocks[split:]], 1):
            fig = plt.figure(figsize=(8.5, 11))
            fig.text(.09,.94,'LITHIUM-7   /   NUCLEAR PHENOMENOLOGY',color='#14646e',fontsize=10)
            title = ('Helicity octupoles in the canonical model' if number == 1 else
                     'Fermi motion and restricted gluon predictions')
            fig.text(.09,.888,title,fontsize=19,weight='bold')
            y = .84
            for block in body:
                if block.startswith('|'):
                    values = [[v.strip() for v in row.strip('|').split('|')] for row in block.splitlines()]
                    ax=fig.add_axes([.09,y-.127,.79,.13])
                    ax.axis('off')
                    table=ax.table(cellText=values[2:],colLabels=values[0],loc='center',cellLoc='center')
                    table.auto_set_font_size(False)
                    table.set_fontsize(10)
                    table.scale(1,1.4)
                    y-=.155
                    continue
                if block.startswith('**'):
                    _,heading,block = block.split('**',2)
                    fig.text(.09,y,heading.rstrip('.'),fontsize=13,weight='bold',color='#14646e')
                    y-=.031
                lines=wrap(block.strip(),width=82,break_long_words=False,break_on_hyphens=False)
                for line in lines:
                    fig.text(.09,y,line,fontsize=10)
                    y-=.020
                y-=.014
            assert y > .044, (number, y)
            fig.text(.09,.04,'Phase II-R     /     Scientific summary',color='#54656a',fontsize=9)
            fig.text(.88,.04,str(number),fontsize=9)
            pdf.savefig(fig)
            plt.close(fig)


if __name__=='__main__':
    main()
