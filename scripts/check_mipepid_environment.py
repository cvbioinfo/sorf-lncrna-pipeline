#!/usr/bin/env python3
import sys
import sklearn

EXPECTED = '0.19.1'
if sklearn.__version__ != EXPECTED:
    sys.exit(f'ERRO: MiPepid requer scikit-learn {EXPECTED}; encontrado {sklearn.__version__}')
print(f'MiPepid environment OK: scikit-learn {sklearn.__version__}')
