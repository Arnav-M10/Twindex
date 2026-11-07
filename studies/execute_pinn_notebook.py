"""Refresh notebook outputs locally without Jupyter; run from the repository root.

Install torch, numpy and matplotlib first. The install cell is Colab-only; this
runner records that it was skipped and executes every other code cell as written.
"""
import base64
import contextlib
import io
import json
from pathlib import Path


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    path = Path('notebooks/pinn_twin.ipynb')
    notebook = json.loads(path.read_text())
    namespace = {'__name__': '__main__'}
    count = 0
    for cell in notebook['cells']:
        if cell['cell_type'] != 'code':
            continue
        count += 1
        cell['execution_count'] = count
        cell['outputs'] = []
        if 'install' in cell['metadata'].get('tags', []):
            cell['outputs'].append(dict(output_type='stream', name='stdout', text=[
                'Local execution: dependencies already installed; skipped Colab install.\n']))
            continue

        def show(output_cell=cell):
            for number in plt.get_fignums():
                figure = plt.figure(number)
                buffer = io.BytesIO()
                figure.savefig(buffer, format='png', dpi=130, bbox_inches='tight')
                output_cell['outputs'].append(dict(output_type='display_data', metadata={}, data={
                    'image/png': base64.b64encode(buffer.getvalue()).decode(),
                    'text/plain': ['<Matplotlib figure: certified twins>']}))
            plt.close('all')

        plt.show = show
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            exec(compile(''.join(cell['source']), str(path), 'exec'), namespace)
        if stream.getvalue():
            cell['outputs'].append(dict(output_type='stream', name='stdout',
                                        text=stream.getvalue().splitlines(True)))
        print(stream.getvalue(), end='', flush=True)
    path.write_text(json.dumps(notebook, indent=1) + '\n')


if __name__ == '__main__':
    main()
