import sys
from .cli import main as cli_main
from .repl import main as repl_main
def main():

    if len(sys.argv) > 1:
        raise SystemExit(cli_main())
    repl_main()
if __name__ == "__main__":
    main()
