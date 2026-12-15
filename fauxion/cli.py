import argparse, subprocess, sys

COMMANDS = {
    "mutate": "Generate mutated reference sequences and ground-truth VCF files",
    "build": "Build FASTQ reads for one simulated barcoded run",
    "batchbuild": "Build simulated runs for every valid recipe in a directory",
    "phygen": "Generate seq-gen phylogenetic tree input files",
    "view": "Inspect average variant distributions across VCF files",
}

BANNER = r"""

 ▄▄▄▄▄▄▄                ▄▄▄▄▄   ▄▄▄▄▄   ▄▄▄    ▄▄▄
███▀▀▀▀▀                 ███  ▄███████▄ ████▄  ███
███▄▄  ▀▀█▄ ██ ██ ██ ██  ███  ███   ███ ███▀██▄███
███▀▀ ▄█▀██ ██ ██  ███   ███  ███▄▄▄███ ███  ▀████
███   ▀█▄██ ▀██▀█ ██ ██ ▄███▄  ▀█████▀  ███    ███
===================================================
"""

def main():
    if (
        len(sys.argv) > 2
        and sys.argv[1] in COMMANDS
        and any(arg in ("-h", "--help") for arg in sys.argv[2:])
    ):
        cmd = [sys.executable, "-m", f"fauxion.{sys.argv[1]}"] + sys.argv[2:]
        sys.exit(subprocess.run(cmd).returncode)

    parser = argparse.ArgumentParser(
        prog="fauxion",
        description=BANNER + "\nONT barcoded sequencing run simulation tool",
        epilog="Run 'fauxion <command> --help' for module options. \nversion: 0.1.1",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    subparsers = parser.add_subparsers(
        dest="command",
        metavar="{mutate,build,batchbuild,phygen,view}",
        required=True,
    )

    for command, description in COMMANDS.items():
        subparser = subparsers.add_parser(
            command,
            help=description,
            description=description,
            add_help=False,
        )
        subparser.add_argument(
            "args",
            nargs=argparse.REMAINDER,
            help="arguments passed to the module",
        )

    if len(sys.argv) == 1:
        parser.print_help()
        return

    ns = parser.parse_args()

    cmd = [sys.executable, "-m", f"fauxion.{ns.command}"] + ns.args
    sys.exit(subprocess.run(cmd).returncode)


if __name__ == "__main__":
    main()