import gzip
import shutil
import sys
with gzip.open(sys.argv[1], 'rb') as source:
    shutil.copyfileobj(source, sys.stdout.buffer, 1024 * 1024)
