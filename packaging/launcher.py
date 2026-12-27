"""Entry point of the frozen program (packaging/gem-rf.spec)."""
import multiprocessing
import sys

from gem.cli import main

if __name__ == "__main__":
    multiprocessing.freeze_support()
    for s in (sys.stdout, sys.stderr):      # a frozen program ignores PYTHONUNBUFFERED; the GUI follows its child's output live
        if s is not None:
            s.reconfigure(line_buffering=True)
    sys.exit(main())
