#!/usr/bin/env python3
"""Package and verify APAURA release assets. No GitHub mutation."""
import argparse
import hashlib
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import tarfile
import zipfile

PLATFORMS = ("linux-arm64", "linux-x64", "macos-arm64", "macos-x64", "windows-x64")

def check_arch(path, platform):
    with path.open("rb") as f:
        header = f.read(64)
        if platform.startswith("linux-"):
            if header[:4] != b"\x7fELF" or header[4:6] != b"\x02\x01":
                raise ValueError(f"Expected little-endian ELF64: {path}")
            actual = struct.unpack_from("<H", header, 18)[0]
            expected = 183 if platform.endswith("arm64") else 62
        elif platform.startswith("macos-"):
            if header[:4] != b"\xcf\xfa\xed\xfe":
                raise ValueError(f"Expected little-endian Mach-O 64-bit: {path}")
            actual = struct.unpack_from("<I", header, 4)[0]
            expected = 0x0100000C if platform.endswith("arm64") else 0x01000007
        else:
            if header[:2] != b"MZ":
                raise ValueError(f"Expected PE executable: {path}")
            pe_offset = struct.unpack_from("<I", header, 0x3C)[0]
            f.seek(pe_offset)
            if f.read(4) != b"PE\x00\x00":
                raise ValueError(f"Invalid PE signature: {path}")
            actual = struct.unpack("<H", f.read(2))[0]
            expected = 0x8664
    if actual != expected:
        raise ValueError(f"Wrong architecture: {path}, {actual:#x} != {expected:#x}")

def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def checksum(path):
    path.with_name(path.name + ".sha256").write_text(f"{digest(path)}  {path.name}\n", encoding="ascii")

def names(tag, platform):
    base = f"apaura-{tag}-{platform}"
    return (base + (".exe" if platform == "windows-x64" else ""),
            base + (".zip" if platform == "windows-x64" else ".tar.gz"))

def package(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    raw, archive = names(args.tag, args.platform)
    exe = "apaura.exe" if args.platform == "windows-x64" else "apaura"
    binary = out / raw
    check_arch(args.binary, args.platform)
    shutil.copy2(args.binary, binary)
    binary.chmod(0o755)
    info = out / f"BUILD_INFO-{args.platform}.txt"
    shutil.copyfile(args.info, info)
    # Use the exact tagged license bytes even if Windows checks out CRLF.
    with tempfile.TemporaryDirectory() as temp:
        entries = [(binary, exe), (info, "BUILD_INFO.txt")]
        for source, name in (("LICENSE", "LICENSE.txt"), ("NOTICE.md", "NOTICE.md")):
            path = Path(temp) / name
            path.write_bytes(subprocess.check_output(["git", "show", f"HEAD:{source}"]))
            entries.append((path, name))
        if archive.endswith(".zip"):
            with zipfile.ZipFile(out / archive, "w", compression=zipfile.ZIP_DEFLATED) as z:
                for file, name in entries:
                    z.write(file, name)
        else:
            with tarfile.open(out / archive, "w:gz") as tar:
                for file, name in entries:
                    tar.add(file, arcname=name, recursive=False)
    for file in (binary, out / archive):
        checksum(file)
    print(f"PASS {args.platform}: architecture and package creation")

def verify_info(file, tag, sha, platform):
    data = {}
    for line in file.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            data[k] = v
    for key, expected in (("release", tag), ("commit", sha), ("platform", platform)):
        if data.get(key) != expected:
            raise ValueError(f"Incorrect {key} in {file}: {data.get(key)!r}")

def verify(args):
    out = args.output
    tag, sha = args.tag, args.commit
    expected = {f"APAURA-{tag}.jar", f"APAURA-{tag}.jar.sha256",
                "BUILD_INFO-portable-jar.txt", "LICENSE.txt", "NOTICE.md",
                f"RELEASE_NOTES_{tag}.md"}
    verify_info(out / "BUILD_INFO-portable-jar.txt", tag, sha, "portable-jar")
    jar = out / f"APAURA-{tag}.jar"
    with zipfile.ZipFile(jar) as z:
        for name in ("org/apaura/APAURA.class", "org/apaura/stats/QuasiDirichletMultinomial.class"):
            if name not in z.namelist():
                raise ValueError(f"Missing class in {jar}: {name}")
    for platform in PLATFORMS:
        raw, archive = names(tag, platform)
        info = f"BUILD_INFO-{platform}.txt"
        expected.update((raw, archive, raw + ".sha256", archive + ".sha256", info))
        check_arch(out / raw, platform)
        verify_info(out / info, tag, sha, platform)
        exe = "apaura.exe" if platform == "windows-x64" else "apaura"
        files = {exe: raw, "BUILD_INFO.txt": info, "LICENSE.txt": "LICENSE.txt", "NOTICE.md": "NOTICE.md"}
        if archive.endswith(".zip"):
            with zipfile.ZipFile(out / archive) as z:
                if set(z.namelist()) != set(files):
                    raise ValueError(f"Unexpected archive entries: {archive}")
                for inner, outer in files.items():
                    if hashlib.sha256(z.read(inner)).hexdigest() != digest(out / outer):
                        raise ValueError(f"Archive contents differ: {archive}/{inner}")
        else:
            with tarfile.open(out / archive, "r:gz") as tar:
                if set(tar.getnames()) != set(files):
                    raise ValueError(f"Unexpected archive entries: {archive}")
                for inner, outer in files.items():
                    member = tar.getmember(inner)
                    if not member.isfile() or (inner == exe and not (member.mode & 0o111)):
                        raise ValueError(f"Archive member mode/type: {archive}/{inner}")
                    with tar.extractfile(member) as f:
                        if hashlib.sha256(f.read()).hexdigest() != digest(out / outer):
                            raise ValueError(f"Archive contents differ: {archive}/{inner}")
    actual = {p.name for p in out.iterdir()}
    if actual != expected:
        raise ValueError(f"Unexpected assets: {sorted(actual-expected)}; missing: {sorted(expected-actual)}")
    for path in sorted(out.glob("*.sha256")):
        name = path.name[:-7]
        wanted = f"{digest(out / name)}  {name}"
        if path.read_text(encoding="ascii").strip() != wanted:
            raise ValueError(f"Checksum mismatch: {path}")
    (out / "SHA256SUMS.txt").write_text(
        "".join(f"{digest(out / name)}  {name}\n" for name in sorted(expected)), encoding="ascii")
    print(f"PASS: five native platforms, portable JAR, archives, build provenance, checksums ({len(expected)+1} assets)")

def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="command", required=True)
    b = sub.add_parser("package")
    b.add_argument("--platform", choices=PLATFORMS, required=True)
    b.add_argument("--binary", type=Path, required=True)
    b.add_argument("--info", type=Path, required=True)
    v = sub.add_parser("verify")
    v.add_argument("--commit", required=True)
    for cmd in (b, v):
        cmd.add_argument("--tag", required=True)
        cmd.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    (package if args.command == "package" else verify)(args)

if __name__ == "__main__":
    main()
