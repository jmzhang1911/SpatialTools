"""Read native Dash uploads and stage files for readers that require paths."""

import base64
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata
import pandas as pd
import scanpy as sc


def decode_upload(contents, filenames, *, suffixes, max_files):
    if not contents or not filenames:
        raise ValueError("Select a file first")
    if isinstance(contents, str):
        contents, filenames = [contents], [filenames]
    if len(contents) != len(filenames) or len(contents) > max_files:
        raise ValueError(f"Select up to {max_files} files")

    files = {}
    for filename, encoded in zip(filenames, contents):
        if Path(filename).name != filename or "\\" in filename or Path(filename).suffix.lower() not in suffixes:
            raise ValueError(f"Unsupported filename: {filename}")
        if filename in files:
            raise ValueError("Upload files with unique names")
        header, separator, payload = encoded.partition(",")
        if not separator or not header.endswith(";base64"):
            raise ValueError("Invalid upload")
        files[filename] = base64.b64decode(payload, validate=True)
    return files


@contextmanager
def staged_files(files):
    with TemporaryDirectory(prefix="spatialtools-") as root:
        directory = Path(root)
        for filename, content in files.items():
            (directory / filename).write_bytes(content)
        yield directory


def load_annotations(files):
    data = {}
    with staged_files(files) as directory:
        for filename in files:
            path = directory / filename
            suffix = path.suffix.lower()
            if suffix == ".csv":
                frame = pd.read_csv(path)
                if len(frame.columns) == 1 and "\t" in str(frame.columns[0]):
                    frame = pd.read_csv(path, sep="\t")
                data[filename] = frame
            elif suffix == ".xls":
                data[filename] = pd.read_csv(path, sep="\t")
            elif suffix == ".loom":
                data[filename] = sc.read_loom(path)
            else:
                data[filename] = anndata.read_h5ad(path)
    return data
