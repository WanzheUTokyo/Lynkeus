"""Where the model files live and how they are fetched."""
from __future__ import annotations

import hashlib
import http.client
import os
import shutil
import ssl
import subprocess
import urllib.request
from pathlib import Path

# Files of the model, with the SHA-256 of the release.
FILES = {
    "model.safetensors": "e4ff86a2a32dc33f56355f0e4608b59ebc3197e9a5e06ec4e8b045da07d9fe26",
    "config.json": "19e75fbf72c75c776326c0d84e9b155a323e97abe09d4c279e8cd73510af5377",
    "genes.tsv": "74ff7066960ccdc3337d5a700761db91ddb75c32ef58cb723e426a9936e29876",
    "reference.npz": "d8d90e4f9746a156a1c4dd71f9966ec9c00e82a5ce0d06b5f0e0c5afc9717403",
}
# Files of the text encoder, fetched with `lynkeus fetch --text` or at the first call of Lynkeus.encode_text.
TEXT_FILES = {
    "text_encoder.safetensors": "a153677f1ec5c67f6f054f9a4608b60ca8ba6ac518ad535ea7306a01c0df8794",
    "text_config.json": "39adcebdef42b32bb802ec1ec009720eb91a1e65d577a2c9da3d5044b166bd21",
    "text_vocab.txt": "79489a52be45e6fa033521e8ce8e4f62aedc0a742ee2aa6fc04667e5b0b1454d",
}
# Reference cells of the neighbour vote, fetched with `lynkeus fetch --cells`.
CELL_FILES = {
    "reference_cells.npz": "36aab639c5e9e562a97b81d4e3032c998e8dc3c0a9ab41f7ee420455ae69f0f9",
}
# Address of one file of the release, a pattern with {name}; LYNKEUS_WEIGHTS_URL replaces it.
URL = "https://github.com/WanzheUTokyo/Lynkeus/releases/download/v1.0.0/{name}"
RECORD = "https://lynkeusatlas.com/resources.html"


def weights_dir(path: str | os.PathLike | None = None) -> Path:
    """Folder that holds the model files: `path`, else $LYNKEUS_WEIGHTS, else `weights/` of a clone of the repository, else the user cache."""
    if path is not None:
        return Path(path).expanduser()
    if os.environ.get("LYNKEUS_WEIGHTS"):
        return Path(os.environ["LYNKEUS_WEIGHTS"]).expanduser()
    clone = Path(__file__).resolve().parent.parent / "weights"
    if clone.is_dir():
        return clone
    cache = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    return cache / "lynkeus"


def sha256(path: str | os.PathLike) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def _open(address: str, classical: bool):
    context = None
    if classical:
        # One classical curve keeps the TLS hello small; the larger default hello of recent OpenSSL is dropped on some networks.
        context = ssl.create_default_context()
        context.set_ecdh_curve("prime256v1")
    request = urllib.request.Request(address, headers={"User-Agent": "lynkeus"})
    return urllib.request.urlopen(request, timeout=30, context=context)


def _download(address: str, target: Path, tools: list[str]) -> None:
    """Write the file at `address` to `target`.  Tried in turn: Python, Python with a classical key exchange, curl."""
    failure: Exception | str = "no download tool"
    while tools:
        try:
            if tools[0] in ("python", "python-classical"):
                with _open(address, tools[0] == "python-classical") as response, open(target, "wb") as fh:
                    shutil.copyfileobj(response, fh, 1 << 22)
            else:
                subprocess.run([tools[0], "-fsSL", "--retry", "2", "-o", str(target), address], check=True)
            return
        except (OSError, ValueError, http.client.HTTPException, subprocess.CalledProcessError) as error:
            failure = error
            tools.pop(0)                                # not tried again for the next file
    raise OSError(f"{address} could not be downloaded ({failure}); see {RECORD} for where the model files are released")


def fetch_weights(path: str | os.PathLike | None = None, url: str | None = None, verify: bool = True, text: bool = False, cells: bool = False) -> Path:
    """Download the model files that are missing in the folder and check them against the release checksums; `text` adds the text
    encoder, `cells` the reference cells of the neighbour vote."""
    folder = weights_dir(path)
    folder.mkdir(parents=True, exist_ok=True)
    pattern = url or os.environ.get("LYNKEUS_WEIGHTS_URL") or URL
    tools = ["python", "python-classical"] + ([shutil.which("curl")] if shutil.which("curl") else [])
    for name, expected in (FILES | (TEXT_FILES if text else {}) | (CELL_FILES if cells else {})).items():
        target = folder / name
        if not target.exists():
            if not pattern:
                raise OSError(f"{target} is missing and no download address is set (LYNKEUS_WEIGHTS_URL); see {RECORD} for where the model files are released")
            partial = folder / f".{name}.part"
            print(f"[lynkeus] downloading {name}", flush=True)
            _download(pattern.format(name=name), partial, tools)
            if verify and expected and sha256(partial) != expected:
                partial.unlink()
                raise OSError(f"{name}: the downloaded file does not match the checksum of the release")
            os.replace(partial, target)
        elif verify and expected and sha256(target) != expected:
            raise OSError(f"{target} does not match the checksum of the release")
    return folder
