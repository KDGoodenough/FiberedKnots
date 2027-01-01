"""Bundle the 3D viewer as a standalone HTML file using Python 3."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
src = root / 'src'
modules = ('torus', 'braids', 'eight', 'weaving', 'cycle', 'books', 'render', 'app')
html = (src / 'shell.html').read_text(encoding='utf-8')
code = '\n'.join((src / f'{name}.js').read_text(encoding='utf-8') for name in modules)
css = (src / 'style.css').read_text(encoding='utf-8')
output = html.replace('/*CODE*/', code).replace('/*STYLE*/', css)
# Use the repository root for GitHub Pages and dist for a managed preview.
target = root / 'dist' if (root / '.openai' / 'hosting.json').exists() else root
target.mkdir(exist_ok=True)
(target / 'index.html').write_text(output, encoding='utf-8')
