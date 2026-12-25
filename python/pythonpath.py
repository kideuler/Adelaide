"""Appends a folder to the environment variable PYTHONPATH: python3 pythonpath.py folder

No program can change the variables of the shell that has started it. So this writes into the file
that the shell reads when it starts. The folder takes the place of the one from the last time.
"""
import os
import re
import shlex
import shutil
import sys
from pathlib import Path

BEGIN = "# >>> Python module of Adelaide >>>"
END = "# <<< Python module of Adelaide <<<"


def startup_file():
    """The file that the shell of this user reads, or None if it is not known."""
    if os.name != "posix":
        return None
    import pwd

    if os.geteuid() == 0 and "SUDO_UID" in os.environ:  # sudo cmake --install: not for root
        user = pwd.getpwuid(int(os.environ["SUDO_UID"]))
        home, shell = Path(user.pw_dir), user.pw_shell
        os.setegid(user.pw_gid)
        os.seteuid(user.pw_uid)
    else:
        home = Path.home()
        shell = os.environ.get("SHELL") or pwd.getpwuid(os.getuid()).pw_shell
    shell = Path(shell).name
    if shell == "bash" and sys.platform == "darwin":  # its terminals start login shells
        names = [".bash_profile", ".bash_login", ".profile"]  # bash reads only the first of them
        return next((home / name for name in names if (home / name).exists()), home / names[0])
    if shell == "bash":
        return home / ".bashrc"
    if shell == "zsh":
        return Path(os.environ.get("ZDOTDIR") or home) / ".zshrc"
    if shell == "fish":
        config = Path(os.environ.get("XDG_CONFIG_HOME") or home / ".config")
        return config / "fish/conf.d/adelaide.fish"
    if shell in ("sh", "dash", "ksh"):
        return home / ".profile"
    return None


def append(folder, file):
    """Lets the shell append the folder when it reads this file. Tells if that is new."""
    folder = shlex.quote(folder)
    if file.suffix == ".fish":
        line = f"contains -- {folder} $PYTHONPATH; or set -gxa PYTHONPATH {folder}"
    else:
        line = (f'case ":$PYTHONPATH:" in *:{folder}:*) ;; '
                f'*) export PYTHONPATH="${{PYTHONPATH:+$PYTHONPATH:}}"{folder} ;; esac')
    lines = f"{BEGIN}\n{line}\n{END}\n"

    file = file.resolve()  # it can be a link
    old = file.read_bytes().decode(errors="surrogateescape") if file.exists() else ""
    new, found = re.subn(f"^{BEGIN}\n.*\n{END}\n?", lambda _: lines, old, flags=re.MULTILINE)
    if not found:
        new = old + ("\n" if old and not old.endswith("\n") else "") + lines
    if new == old:
        return False
    file.parent.mkdir(parents=True, exist_ok=True)
    draft = file.with_name(file.name + ".adelaide")
    try:  # nothing is lost if this fails, for example because the disk is full
        draft.touch()
        if file.exists():
            shutil.copymode(file, draft)  # before there is anything to read in it
        draft.write_bytes(new.encode(errors="surrogateescape"))
        draft.replace(file)
    finally:
        draft.unlink(missing_ok=True)
    return True


def main(folder):
    try:
        file = startup_file()
        if file:
            if append(folder, file):
                print(f"PYTHONPATH: {file} now appends {folder}\n"
                      f"That is for new shells. For this one: source {shlex.quote(str(file))}")
            return
    except Exception as e:  # a build must not fail because of that
        print(f"PYTHONPATH stays as it is: {e}")
    print(f"To use adelaide in Python, append this folder to PYTHONPATH: {folder}")


if __name__ == "__main__":
    sys.stdout.reconfigure(errors="backslashreplace")
    main(sys.argv[1])
