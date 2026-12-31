"""Build a deterministic source-only capsule for the native scalar CLI."""
import hashlib
import io
from pathlib import Path
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]
FILES = (
    "bin/vane-scalar",
    "bqn/cli/scalar_diffusion.bqn",
    "bqn/lib/stencils.bqn",
    "bqn/lib/tensor.bqn",
    "bqn/physics/scalar_diffusion.bqn",
    "docs/SCALAR_CLI.md",
    "scripts/package_scalar_source.py",
    "scripts/verify_scalar_cli.py",
    "tests/bqn/test_scalar_diffusion.bqn",
    "tests/bqn/test_stencil_native.bqn",
    "tests/bqn/test_tensor_native.bqn",
)


def package(output):
    content = {name: (ROOT / name).read_bytes() for name in sorted(FILES)}
    manifest = "".join(f"{hashlib.sha256(body).hexdigest()}  {name}\n"
                       for name, body in content.items()).encode("ascii")
    content["MANIFEST.sha256"] = manifest
    with tarfile.open(output, "w", format=tarfile.USTAR_FORMAT) as archive:
        for name in sorted(content):
            body = content[name]
            info = tarfile.TarInfo(name)
            info.size = len(body)
            info.mode = 0o755 if name == "bin/vane-scalar" else 0o644
            info.mtime = info.uid = info.gid = 0
            info.uname = info.gname = ""
            archive.addfile(info, io.BytesIO(body))


if __name__ == "__main__":
    package(Path(sys.argv[1]))
