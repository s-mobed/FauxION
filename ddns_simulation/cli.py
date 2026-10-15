# I/O
import argparse, os, subprocess, sys

# subcommand conda envs
ENVS = {
    "mutation": "phastsim",
    "runbuilder": "simulation",
    "batchbuild": "simulation",
}

def main():
    parser = argparse.ArgumentParser(
        prog="ddns_simulation",
        description="DDNS simulation tool",
    )

    parser.add_argument("command", choices=ENVS.keys())
    parser.add_argument("args", nargs=argparse.REMAINDER,
                        help="arguments passed to the module")
    ns = parser.parse_args()

    env = ENVS[ns.command]
    module = f"ddns_simulation.{ns.command}"

    if os.environ.get("CONDA_DEFAULT_ENV") == env:
        cmd = [sys.executable, "-m", module] + ns.args
    else:
        cmd = ["conda", "run", "--no-capture-output", "-n", env,
               "python", "-m", module] + ns.args

    sys.exit(subprocess.run(cmd).returncode)


if __name__ == "__main__":
    main()