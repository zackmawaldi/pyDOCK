"""Where the programs this package ships are: DOCK and the programs blastermaster runs, built
for this platform into pydock/bin/ when the wheel is made."""
import os

import pydock


def program_path(name: str) -> str:
    """Path of one of the programs built into this package (e.g. "dock", "reduce")."""
    file_name = f"{name}.exe" if os.name == "nt" else name
    for package_dir in pydock.__path__:  # (more than one in an editable install)
        path = os.path.join(package_dir, "bin", file_name)
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"program `{name}` not found in {[os.path.join(d, 'bin') for d in pydock.__path__]}")
