"""E2: the commands the interface shows are quoted for the shell the person types into.

Round trip through the real shells of this machine (bash, Windows PowerShell, cmd): the program must receive exactly
the list of arguments the generator was given, or the generator must refuse with a message that names another shell.
A Python start costs more than a second on a busy machine, so each shell gets ONE line holding every value: if one
value broke the quoting, the received list differs at its position."""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from grnbench.ui import logic

DUMP = "import sys,json;print(json.dumps(sys.argv[1:]))"
HOSTILE = [
    "plain", "with space", "x\u2019; Set-Content canary.txt X #", "x'; Set-Content canary.txt X #",
    "x\u2018; Set-Content canary.txt X #", "x\u201a; Set-Content canary.txt X #", "x\u201b; Set-Content canary.txt X #",
    "it's", "\u2019", "\u2018", "\u201a", "\u201b", "''", "'", 'say "hi"', 'a b "c"', "\u201cfancy\u201d",
    "a&b", "a & b", "a|b", "T|reg", "a;b", "a ; b", "$(echo pwn)", "`id`", "${HOME}", "$env:PATH", "%PATH%", "%VAR%",
    "!x!", "^caret", "a<b>c", ">out.txt", "a&&b", "a||b", "trailing\\", "with space\\", "two\\\\", "",
    "\u00fcn\u00ef\u00a9\u00f8d\u00e9", "\u65e5\u672c\u8a9e", "emoji \U0001f600", "-leading-dash", "--flag=value",
    "--subset-value=CD4 T", "C:\\data\\my file.h5ad", "C:\\data\\x.h5ad", "\\\\server\\share\\x", "~", "*", "?",
    "[abc]", "{a,b}", "a\tb", "  padded  ", "#hash", "a#b", "@splat", "@{a=1}", "(paren)", "NK(bright)", "CD4+ T cells",
    "1e3", "0x10", "-0.5", "1.50", "a,b", "--%", "a\u00a0b", "a\nb", "a\rb", "x\u2028y", "-Dfoo.bar=1", "a=b",
    ":material/x:", "http://127.0.0.1:8799/ct.png",
]
LINE_BREAKS = "\r\n\x85\u2028\u2029"


def _bash():
    for cand in (r"C:\Program Files\Git\bin\bash.exe", r"C:\Program Files\Git\usr\bin\bash.exe"):
        if Path(cand).is_file():
            return cand
    found = shutil.which("bash")
    if found and "system32" not in found.lower():
        return found
    return None


def _env():
    env = dict(os.environ)
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    env.update(MSYS_NO_PATHCONV="1", MSYS2_ARG_CONV_EXCL="*", PYTHONUTF8="1")
    return env


def _argv(values):
    return ["python", "-S", "-c", DUMP, *values]


def _run(shell, command, cwd):
    """Run one command line in a real shell the way a person pasting it would; return the program's argv list."""
    cwd = Path(cwd)
    if shell == "bash":
        script = cwd / "t.sh"
        script.write_text(command + "\n", encoding="utf-8", newline="\n")
        res = subprocess.run([_bash(), str(script)], capture_output=True, text=True, cwd=cwd, env=_env(), timeout=120)
    elif shell == "powershell":
        script = cwd / "t.ps1"
        script.write_text(command + "\n", encoding="utf-8-sig")
        res = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass",
                              "-File", str(script)], capture_output=True, text=True, cwd=cwd, env=_env(), timeout=120)
    else:
        res = subprocess.run('cmd /s /c "' + command + '"', capture_output=True, text=True, cwd=cwd, env=_env(),
                             timeout=120)
    assert res.returncode == 0, (shell, command, res.stdout, res.stderr)
    return json.loads(res.stdout.strip().splitlines()[-1])


needs_bash = pytest.mark.skipif(_bash() is None, reason="no bash on this machine")
needs_windows = pytest.mark.skipif(os.name != "nt", reason="PowerShell and cmd round trips run on Windows")


def _split(shell, values):
    """(values the generator writes, values it refuses) for one shell."""
    kept, refused = [], []
    for v in values:
        try:
            logic.shell_command(["p", v], shell)
            kept.append(v)
        except logic.ShellQuoteError:
            refused.append(v)
    return kept, refused


def test_bash_quoting_is_shlex_and_unchanged():
    import shlex
    argv = ["grnbench", "prep", r"C:\data\my counts.h5ad", "--subset-value", "T|reg", "--x", "a$b`c'd\"e"]
    assert logic.shell_command(argv) == shlex.join(argv) == logic.shell_command(argv, "bash")
    assert shlex.split(logic.shell_command(argv)) == argv


def test_unknown_shell_and_null_are_refused():
    with pytest.raises(ValueError):
        logic.shell_command(["a"], "zsh")
    for shell in logic.SHELLS:
        with pytest.raises(logic.ShellQuoteError):
            logic.shell_command(["a", "b\x00c"], shell)


def test_the_default_shell_follows_the_platform():
    assert logic.default_shell() == ("powershell" if os.name == "nt" else "bash")
    assert set(logic.SHELL_NAMES) == set(logic.SHELLS) == set(logic.SHELL_LANGUAGE)


def test_powershell_doubles_every_quote_character_it_reads_as_a_quote():
    out = logic.shell_command(["grnbench", "x\u2019; Set-Content canary.txt X #"], "powershell")
    assert out == "grnbench 'x\u2019\u2019; Set-Content canary.txt X #'"
    for q in "'\u2018\u2019\u201a\u201b":
        assert logic.shell_command(["p", f"a{q}b"], "powershell") == f"p 'a{q}{q}b'"


def test_powershell_never_leaves_a_number_or_list_to_be_parsed():
    out = logic.shell_command(["grnbench", "--seed", "0", "1e3", "a,b", "-0.5", "--x=1"], "powershell")
    assert out == "grnbench --seed '0' '1e3' 'a,b' '-0.5' '--x=1'"


def test_a_quoted_program_name_gets_the_call_operator_in_powershell():
    assert logic.shell_command([r"C:\Program Files\x\grnbench.exe", "prep"], "powershell") == (
        r"& 'C:\Program Files\x\grnbench.exe' prep")
    assert logic.shell_command([r"C:\Program Files\x\grnbench.exe", "prep"], "cmd") == (
        r'"C:\Program Files\x\grnbench.exe" prep')


def test_refusals_say_which_shell_to_use():
    for shell, value in [("powershell", 'a"b'), ("powershell", ""), ("powershell", "a\nb"), ("powershell", "a b\\"),
                         ("powershell", "--%"), ("cmd", 'a"b'), ("cmd", "100%"), ("cmd", "a^b"), ("cmd", "a!b"),
                         ("cmd", "a\nb")]:
        with pytest.raises(logic.ShellQuoteError) as info:
            logic.shell_command(["grnbench", value], shell)
        text = str(info.value)
        assert "Use the" in text and "version of this command" in text
        assert "Error" not in text and "Traceback" not in text


def test_the_hostile_list_is_long_enough():
    assert len(HOSTILE) >= 40


@needs_bash
@needs_windows
def test_bash_round_trip_over_hostile_values(tmp_path):
    values = [v for v in HOSTILE if "\r" not in v]       # Git Bash for Windows drops a CR when it reads a script
    kept, refused = _split("bash", values)
    assert refused == []
    assert _run("bash", logic.shell_command(_argv(kept), "bash"), tmp_path) == kept


@needs_windows
def test_powershell_round_trip_over_hostile_values(tmp_path):
    if shutil.which("powershell.exe") is None:
        pytest.skip("no powershell.exe")
    kept, refused = _split("powershell", HOSTILE)
    # the refusals are exactly the declared set: refusing more would make the quoting useless
    declared = {v for v in HOSTILE if v in ("", "--%") or '"' in v or any(c in v for c in LINE_BREAKS)
                or (any(c.isspace() for c in v) and v.endswith("\\"))}
    assert set(refused) == declared, set(refused) ^ declared
    for must in ("x\u2019; Set-Content canary.txt X #", "x\u2018; Set-Content canary.txt X #",
                 "x\u201a; Set-Content canary.txt X #", "x\u201b; Set-Content canary.txt X #",
                 "x'; Set-Content canary.txt X #", "it's", "\u2019", "a&b", "$(echo pwn)", "`id`", "%PATH%",
                 "trailing\\", "C:\\data\\my file.h5ad", "\u65e5\u672c\u8a9e", "1e3", "a,b", "-Dfoo.bar=1", "@{a=1}",
                 "0x10", "-0.5"):
        assert must in kept, must
    assert _run("powershell", logic.shell_command(_argv(kept), "powershell"), tmp_path) == kept
    assert not (tmp_path / "canary.txt").exists(), "a label ran a command"


@needs_windows
def test_cmd_round_trip_over_hostile_values(tmp_path):
    kept, refused = _split("cmd", HOSTILE)
    declared = {v for v in HOSTILE if any(c in v for c in '"%^!' + LINE_BREAKS)}
    assert set(refused) == declared, set(refused) ^ declared
    for must in ("a&b", "a & b", "a|b", "a;b", "a<b>c", ">out.txt", "a&&b", "it's", "\u2019", "trailing\\",
                 "with space\\", "two\\\\", "", "C:\\data\\my file.h5ad", "\u65e5\u672c\u8a9e", "$(echo pwn)"):
        assert must in kept, must
    assert _run("cmd", logic.shell_command(_argv(kept), "cmd"), tmp_path) == kept
    assert not (tmp_path / "out.txt").exists() and not (tmp_path / "canary.txt").exists()


@needs_windows
def test_cmd_paths_with_backslashes_keep_no_literal_single_quotes(tmp_path):
    path = r"C:\data\x.h5ad"
    assert _run("cmd", logic.shell_command(_argv([path, "--subset-value=T cell"]), "cmd"), tmp_path) == [
        path, "--subset-value=T cell"]
