import os
from pathlib import Path
from typing import Optional

import requests
import yaml
from tqdm import tqdm

import vlab4mic

headers = {
    "User-Agent": (
        "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
        "AppleWebKit/537.36 (KHTML, like Gecko) Chrome/102.0.0.0 Safari/537.36"
    ),
    "Accept": "application/json, text/plain, */*",
    "Accept-Language": "en-GB",
    # 'Accept-Encoding': 'gzip, deflate, br',
    "Referer": "https://henriqueslab.org/",
    "Origin": "https://henriqueslab.org",
    "Connection": "keep-alive",
    "Sec-Fetch-Dest": "empty",
    "Sec-Fetch-Mode": "cors",
    "Sec-Fetch-Site": "same-site",
    "Pragma": "no-cache",
    "Cache-Control": "no-cache",
}


def get_structure_download_dir() -> Path:
    """Return the directory used for downloaded structure CIF files."""
    default_dir = Path.home() / ".vlab4mic" / "structures"
    return Path(os.environ.get("VLAB4MIC_STRUCTURE_DIR", default_dir))


def download_suggested_structures(
    data_path: Optional[str] = None,
    download_dir: Optional[str] = None,
) -> None:
    """
    Downloads the RCSB *.cif file of each structure configured in the given path.

    Configuration files whose name starts with ``_template`` are skipped, and
    so are structures whose .cif file already exists.

    Args:
        data_path: The path to the data directory containing a ``structures``
            subfolder with YAML configuration files. Defaults to the installed
            package configs directory (``vlab4mic/configs``).
        download_dir: Directory where downloaded ``.cif`` files are written.
            Defaults to ``VLAB4MIC_STRUCTURE_DIR`` when set, otherwise
            ``~/.vlab4mic/structures``.

    Returns:
        None
    """

    if data_path is None:
        data_path = os.path.join(os.path.dirname(vlab4mic.__file__), "configs")

    structures_path = Path(data_path) / "structures"
    cifs_path = (
        Path(download_dir) if download_dir is not None else get_structure_download_dir()
    )
    cifs_path.mkdir(parents=True, exist_ok=True)

    for filename in structures_path.glob("*.yaml"):
        if filename.stem.startswith("_template"):
            continue

        with open(filename, "r") as f:
            data = yaml.load(f, Loader=yaml.FullLoader)

        id = data["model"]["ID"]
        title = data["model"]["title"]
        cifs_filename = cifs_path / f"{id}.cif"

        if cifs_filename.exists():
            print(f"{title} - [{cifs_filename}] already exists. Skipping...")
            continue

        print(f"Downloading {title} - [{cifs_filename}]...")
        url = f"https://files.rcsb.org/download/{id}.cif"
        download_file(url, cifs_filename)


def download_file(url: str, fname: str, chunk_size: int = 1024) -> None:
    """Downloads a file from the given URL and saves it to the specified file name.

    Args:
        url: The URL of the file to download.
        fname: The file name to save the downloaded file as. Parent
            directories are created if needed.
        chunk_size: The size of the chunks to download the file in, in bytes.
            Defaults to 1024.

    Returns:
        None
    """
    fname = Path(fname)
    fname.parent.mkdir(parents=True, exist_ok=True)
    resp = requests.get(url, stream=True, headers=headers)
    total = int(resp.headers.get("content-length", 0))

    desc = os.path.basename(fname)
    # Truncate description if too long.
    if len(desc) > 50:
        desc = desc[:30] + "..."

    with (
        open(fname, "wb") as file,
        tqdm(
            desc=desc,
            total=total,
            unit="iB",
            unit_scale=True,
            unit_divisor=1024,
        ) as bar,
    ):
        for data in resp.iter_content(chunk_size=chunk_size):
            size = file.write(data)
            bar.update(size)


def verify_structure(structureid: str, structure_dir: Optional[str] = None) -> Path:
    """
    Checks if the structure's .cif already exists; otherwise downloads it.

    Args:
        structureid: The PDB/RCSB ID of the structure (e.g. "7R5K").
        structure_dir: Directory in which the .cif is stored / downloaded to.
            Defaults to ``VLAB4MIC_STRUCTURE_DIR`` when set, otherwise
            ``~/.vlab4mic/structures``.

    Returns:
        Path to the (existing or freshly downloaded) .cif file.
    """

    # get CIF path
    if structure_dir is None:
        structure_dir = get_structure_download_dir()
    cif_file_path = Path(structure_dir) / f"{structureid}.cif"
    cif_file_path.parent.mkdir(parents=True, exist_ok=True)
    if cif_file_path.exists():
        print(f"{structureid} already exists. Skipping...")
        return cif_file_path
    else:
        print(f"Downloading {structureid}...")
        url = f"https://files.rcsb.org/download/{structureid}.cif"
        download_file(url, cif_file_path)
        return cif_file_path
