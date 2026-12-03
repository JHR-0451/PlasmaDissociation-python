"""Check for a newer release of this code, and upgrade to it.

    python update.py            upgrade to the latest release
    python update.py --check    only say whether a newer release exists
    python update.py --force    upgrade even if simulation jobs are queued or running

Releases are the version tags (e.g. v2026.12) of the repository below. Your run/inputs.json and your results
are not touched. run/run.py calls this script with --notice, which prints only if there is a newer release.
"""
import getpass
import os
import re
import subprocess
import sys

URL = os.environ.get("PLASMA_UPDATE_URL", "https://github.com/JHR-0451/PlasmaDissociation-python.git")
PAGE = "https://github.com/JHR-0451/PlasmaDissociation-python/blob/jhr-developments-release/CHANGES.md"
HERE = os.path.dirname(os.path.abspath(__file__))


def run(*cmd, timeout=60):
    """Return (exit code, stdout, stderr) of a command run in the code folder."""
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0")
    try:
        p = subprocess.run(cmd, cwd=HERE, env=env, timeout=timeout, universal_newlines=True,
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return p.returncode, p.stdout.strip(), p.stderr.strip()
    except FileNotFoundError:
        return 127, "", cmd[0] + " not found"
    except subprocess.TimeoutExpired:
        return 124, "", cmd[0] + " timed out"


def latest_release(timeout):
    """Return (tag, commit) of the newest release on GitHub, or (None, reason)."""
    rc, out, err = run("git", "ls-remote", "--tags", URL, timeout=timeout)
    if rc != 0:
        return None, err
    commits = {}
    for line in out.splitlines():
        sha, ref = line.split()
        m = re.match(r"refs/tags/(v\d+(?:\.\d+)*)(\^\{\})?$", ref)
        if m and (m.group(2) or m.group(1) not in commits):      # ^{} = the commit an annotated tag points to
            commits[m.group(1)] = sha
    if not commits:
        return None, "no releases found"
    tag = max(commits, key=lambda t: [int(x) for x in t[1:].split(".")])
    return tag, commits[tag]


def active_jobs():
    """Return the number of this user's simulation jobs in the Slurm queue (None: could not check)."""
    rc, out, err = run("squeue", "-h", "-u", getpass.getuser(), "-o", "%j")
    if rc == 127:
        return 0                                                 # no Slurm on this computer
    if rc != 0:
        return None
    return sum(name.strip().startswith(("Plasma_", "Setup_")) for name in out.splitlines())


def main():
    args = sys.argv[1:]
    if set(args) - {"--check", "--force", "--notice"}:
        sys.exit(__doc__)
    notice = "--notice" in args

    rc, top, _ = run("git", "rev-parse", "--show-toplevel")
    if rc != 0 or os.path.realpath(top) != os.path.realpath(HERE):
        if notice:
            return
        sys.exit("This copy was not made with git clone, so it cannot upgrade itself. Clone it again:\n  " + URL)

    tag, commit = latest_release(5 if notice else 60)
    if tag is None:
        if notice:
            return
        sys.exit("Could not check for a new release: " + commit)
    if run("git", "merge-base", "--is-ancestor", commit, "HEAD")[0] == 0:
        if not notice:
            print("Up to date: you have the latest release (" + tag + ").")
        return
    if notice or "--check" in args:
        print("\n*** New release available: " + tag + "   What changed: " + PAGE)
        print("*** To upgrade, when none of your jobs are queued or running:  python "
              + os.path.join(HERE, "update.py") + "\n")
        return

    # Queued and running jobs read the code from this folder, so it must not change under them.
    jobs = active_jobs()
    if jobs != 0 and "--force" not in args:
        what = "Could not check your job queue." if jobs is None else \
               "You have simulation jobs queued or running."
        sys.exit(what + " Not upgraded.\nUpgrade when they have finished, or use --force if they use another copy "
                 "of the code.")
    rc, changed, err = run("git", "status", "--porcelain", "--untracked-files=no")
    if rc != 0 or changed:
        sys.exit("You have changed files that belong to the code. Not upgraded:\n" + (changed or err))

    old = run("git", "rev-parse", "HEAD")[1]
    rc, _, err = run("git", "fetch", URL, "refs/tags/" + tag + ":refs/tags/" + tag, timeout=300)
    if rc == 0:
        rc, _, err = run("git", "merge", "--ff-only", commit)
    if rc != 0:
        sys.exit("Not upgraded:\n" + err)
    print("Upgraded to " + tag + ". What changed: " + PAGE)
    files = run("git", "diff", "--name-only", old, "HEAD")[1].splitlines()
    if "run/inputs.example.json" in files:
        print("The example input changed: compare your run/inputs.json with run/inputs.example.json.")
    if "environment.yml" in files:
        print("The Python environment changed: update yours with  conda env update -n plasma -f environment.yml")


if __name__ == "__main__":
    main()
