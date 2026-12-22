"""Bundle the predictor, parameters and all archived validation predictions."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import gzip

def package(results,out):
    code=Path(__file__).resolve().parent
    with ZipFile(out,'x',compression=ZIP_DEFLATED,compresslevel=7) as z:
        z.write(code/'cli.py','__main__.py')
        z.write(code/'engine.py','engine.py')
        z.write(results/'fitted.npz','fitted.npz')
        z.writestr('validation.csv.gz',gzip.compress((results/'validation.csv').read_bytes(),mtime=0))
