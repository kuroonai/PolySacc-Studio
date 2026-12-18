"""Run the starter minimization of exported files in a simulation program.

The exporters write, for each engine, the files of the system and a starter
input for an energy minimization. This module starts the program on them with
the commands given in ``docs/EXPORT.md`` and reports how the run ended. It
changes none of the exported files; the program writes its own output next to
them. Which program to start comes from the settings of the computer
(``polysacc.recipe.settings``).
"""

from __future__ import annotations

import os
import queue
import shlex
import subprocess
import threading
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from polysacc.recipe.model import RecipeError
from polysacc.recipe.run import ENGINES
from polysacc.recipe.settings import PROGRAMS, Settings, find_program, load_settings

TAIL_LINES = 30
# Under the Windows Subsystem for Linux the hardware detection of hwloc, which
# GROMACS and LAMMPS use, can hang at start-up; these components are left out.
WSL_ENVIRONMENT = {"HWLOC_COMPONENTS": "-gl,-opencl,-levelzero,-pci"}


@dataclass(frozen=True)
class _Plan:
    """What an engine needs for its starter minimization and how it is started.

    ``needs``: files that must exist; a name starting with ``*`` stands for the
    one file with that ending. ``steps``: the arguments of each call, where
    ``{stem}`` is the name of the system. ``output``: the file the program
    writes its account to, when it does not print it.
    """

    needs: tuple[str, ...]
    steps: tuple[tuple[str, ...], ...]
    output: str | None = None


PLANS: dict[str, _Plan] = {
    "gromacs": _Plan(
        ("em.mdp", "*.gro", "*.top"),
        (
            ("grompp", "-f", "em.mdp", "-c", "{stem}.gro", "-p", "{stem}.top", "-o", "em.tpr"),
            ("mdrun", "-deffnm", "em"),
        ),
    ),
    "lammps": _Plan(("in.min", "*.data"), (("-in", "in.min"),)),
    "amber": _Plan(
        ("min.in", "*.prmtop", "*.inpcrd"),
        (
            (
                "-O",
                "-i",
                "min.in",
                "-p",
                "{stem}.prmtop",
                "-c",
                "{stem}.inpcrd",
                "-o",
                "min.out",
                "-r",
                "min.rst",
            ),
        ),
        "min.out",
    ),
    "charmm": _Plan(
        ("charmm_min.inp",), (("-i", "charmm_min.inp", "-o", "charmm_min.out"),), "charmm_min.out"
    ),
    "namd": _Plan(("namd_min.conf",), (("namd_min.conf",),)),
}


@dataclass
class EngineRun:
    """How one minimization ended."""

    engine: str
    directory: Path
    commands: list[list[str]]
    returncode: int | None
    seconds: float
    log: Path
    tail: str
    stopped: bool = False

    @property
    def ok(self) -> bool:
        return self.returncode == 0 and not self.stopped

    def summary(self) -> str:
        if self.stopped:
            state = "stopped before it ended"
        elif self.returncode == 0:
            state = "ended without an error"
        else:
            state = f"failed with exit status {self.returncode}"
        return (
            f"{self.engine}: the minimization {state} after {self.seconds:.1f} s; "
            f"output in {self.log}"
        )


def engine_directory(output: Path | str, engine: str) -> Path:
    """The directory of an engine's files inside the output directory of a run."""
    if engine not in PLANS:
        raise RecipeError(f"there is no engine {engine!r}; known: {', '.join(sorted(PLANS))}")
    return Path(output) / ENGINES[engine][0]


def _stem(directory: Path, plan: _Plan) -> str | None:
    """The name of the system, read from the files; None when files are missing."""
    stem: str | None = None
    for need in plan.needs:
        if need.startswith("*"):
            found = sorted(directory.glob(need))
            if len(found) != 1:
                return None
            stem = found[0].stem
        elif not (directory / need).is_file():
            return None
    return stem or ""


def available(output: Path | str) -> list[str]:
    """The engines whose starter files are in the output directory of a run."""
    return [
        engine
        for engine, plan in PLANS.items()
        if _stem(engine_directory(output, engine), plan) is not None
    ]


def split_command(command: str) -> list[str]:
    """The words of a command from the settings."""
    try:
        words = shlex.split(command, posix=os.name != "nt")
    except ValueError as error:
        raise RecipeError(f"the command {command!r} cannot be read: {error}") from error
    words = [word.strip('"') for word in words]
    if not words:
        raise RecipeError("the command is empty")
    return words


def minimization_commands(output: Path | str, engine: str, command: str) -> list[list[str]]:
    """The calls that run the starter minimization of an engine, in order."""
    directory = engine_directory(output, engine)
    plan = PLANS[engine]
    stem = _stem(directory, plan)
    if stem is None:
        raise RecipeError(
            f"{directory} does not hold the files of {engine} ({', '.join(plan.needs)}): "
            "export for this engine first"
        )
    start = split_command(command)
    return [[*start, *(word.format(stem=stem) for word in step)] for step in plan.steps]


def _environment(program: str) -> dict[str, str]:
    environment = dict(os.environ)
    if Path(program).stem.lower() == "wsl":
        shared = [name for name in environment.get("WSLENV", "").split(":") if name]
        for name, value in WSL_ENVIRONMENT.items():
            environment.setdefault(name, value)
            if name not in shared:
                shared.append(name)
        environment["WSLENV"] = ":".join(shared)
    return environment


def _read(process: subprocess.Popen[str], lines: queue.Queue[str | None]) -> None:
    """Pass on what a program prints, line by line; None marks the end."""
    assert process.stdout is not None
    for line in process.stdout:
        lines.put(line.rstrip("\r\n"))
    lines.put(None)


def minimize(
    output: Path | str,
    engine: str,
    *,
    settings: Settings | None = None,
    command: str | None = None,
    on_output: Callable[[str], None] | None = None,
    stop: Callable[[], bool] | None = None,
    timeout: float | None = None,
) -> EngineRun:
    """Run the starter minimization of ``engine`` on the files in ``output``.

    ``command`` starts the program; without it the settings are asked, then
    the search path. Every line the program prints goes to ``on_output`` and
    to ``minimize_<engine>.log`` next to the files. ``stop`` is asked a few
    times a second and ends the run when it returns true, as does ``timeout``
    (seconds). A program that cannot be started raises ``RecipeError``; a run
    that fails is reported in the result, not raised.
    """
    directory = engine_directory(output, engine)
    if command is None:
        settings = settings if settings is not None else load_settings()
        command = settings.engines.get(engine) or find_program(engine)
    if command is None:
        raise RecipeError(
            f"no program is set for {engine}, and none of {', '.join(PROGRAMS[engine])} is on "
            f"the search path: name it with  polysacc config --engine {engine} COMMAND  "
            "or in the settings of the window"
        )
    commands = minimization_commands(output, engine, command)
    log = directory / f"minimize_{engine}.log"
    emit = on_output or (lambda _line: None)
    began = time.monotonic()
    returncode: int | None = 0
    stopped = False
    kept: list[str] = []
    with log.open("w", encoding="utf-8", newline="\n") as record:

        def say(line: str) -> None:
            record.write(line + "\n")
            record.flush()
            kept.append(line)
            del kept[:-TAIL_LINES]
            emit(line)

        for words in commands:
            say("$ " + " ".join(words))
            try:
                process = subprocess.Popen(
                    words,
                    cwd=directory,
                    stdin=subprocess.DEVNULL,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    env=_environment(words[0]),
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                )
            except OSError as error:
                raise RecipeError(f"{words[0]} could not be started: {error}") from error
            lines: queue.Queue[str | None] = queue.Queue()
            threading.Thread(target=_read, args=(process, lines), daemon=True).start()
            while True:
                try:
                    line = lines.get(timeout=0.2)
                except queue.Empty:
                    line = ""
                else:
                    if line is None:
                        break
                    say(line)
                late = timeout is not None and time.monotonic() - began > timeout
                if not stopped and ((stop is not None and stop()) or late):
                    stopped = True
                    process.terminate()
                    say("stopped: the time limit was reached" if late else "stopped on request")
            returncode = process.wait()
            if returncode != 0 or stopped:
                break
    tail = "\n".join(kept)
    account = PLANS[engine].output
    if account is not None and (directory / account).is_file():
        text = (directory / account).read_text(encoding="utf-8", errors="replace").splitlines()
        tail = "\n".join(text[-TAIL_LINES:])
    return EngineRun(
        engine, directory, commands, returncode, time.monotonic() - began, log, tail, stopped
    )
