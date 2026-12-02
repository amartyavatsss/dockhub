#!/bin/sh
'''exec' "/Users/amartyavats/Desktop/untitled folder/DockHub/backend/venv311/bin/python" "$0" "$@"
' '''
import sys
from meeko.cli.mk_prepare_receptor import main
if __name__ == '__main__':
    sys.argv[0] = sys.argv[0].removesuffix('.exe')
    sys.exit(main())
