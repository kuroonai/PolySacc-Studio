"""Entry point of the bundled window: the same as 'polysacc studio'."""

import sys

from polysacc.cli import main

if __name__ == "__main__":
    sys.exit(main(["studio", *sys.argv[1:]]))
