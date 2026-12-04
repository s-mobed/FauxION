# I/O
import argparse, subprocess, sys

# available subcommands
COMMANDS = ("mutate", "build", "batchbuild", "phygen", "view")


def main():
    parser = argparse.ArgumentParser(
        prog="fauxion",
        description="ONT barcoded sequencing run simulation tool",
    )

    parser.add_argument("command", choices=COMMANDS)
    parser.add_argument("args", nargs=argparse.REMAINDER,
                        help="arguments passed to the module")
    ns = parser.parse_args()

    cmd = [sys.executable, "-m", f"fauxion.{ns.command}"] + ns.args
    sys.exit(subprocess.run(cmd).returncode)


if __name__ == "__main__":
    main()