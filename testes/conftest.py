"""Deixa os módulos de src/ importáveis nos testes (ex.: `import sir_edo`)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
