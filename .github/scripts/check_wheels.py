"""Check the original and sdist-rebuilt wheels are pure Python with matching filenames."""
import glob, pathlib, zipfile

NATIVE_SUFFIXES = (".so", ".pyd", ".dll", ".dylib", ".exe", ".a", ".lib", ".o")

def check(name: str, whl: pathlib.Path) -> None:
    print(f"[check] {name}: {whl.name}")
    # Filename must use the -py3-none-any.whl delimiter, e.g.
    # hicola_frontend-2.0.0-py3-none-any.whl.
    assert name.endswith("-py3-none-any.whl"), \
        f"unexpected wheel filename: {name}"
    zf = zipfile.ZipFile(whl)
    names = zf.namelist()
    wheel_meta = [n for n in names if n.endswith("WHEEL")]
    assert len(wheel_meta) == 1, "missing WHEEL metadata"
    meta = {
        line.split(":", 1)[0].strip(): line.split(":", 1)[1].strip()
        for line in zf.read(wheel_meta[0]).decode("utf-8").splitlines()
        if ":" in line
    }
    assert meta.get("Root-Is-Purelib") == "true", \
        f"wheel is not purelib: {meta.get('Root-Is-Purelib')}"
    assert meta.get("Tag") == "py3-none-any", \
        f"wheel tag is not py3-none-any: {meta.get('Tag')}"
    for n in names:
        lc = n.lower()
        for suffix in NATIVE_SUFFIXES:
            assert not lc.endswith(suffix), \
                f"compiled/native artifact found in {name}: {n}"
        # Versioned shared objects, e.g. libfoo.so.1 or libfoo.so.1.2
        # (a plain ".so" file is already rejected above).
        if ".so." in lc:
            raise AssertionError(
                f"versioned shared object found in {name}: {n}")
    print(f"[check] {name}: OK ({len(names)} files)")

original = sorted(glob.glob("dist/*.whl"))
rebuilt = sorted(glob.glob("dist-sdist/*.whl"))
assert len(original) == 1, \
    f"expected exactly one original wheel, got: {original}"
assert len(rebuilt) == 1, \
    f"expected exactly one sdist-rebuilt wheel, got: {rebuilt}"
# The rebuilt wheel must have the SAME filename as the original.
assert pathlib.Path(original[0]).name == pathlib.Path(rebuilt[0]).name, \
    f"filenames differ: {original[0]} vs {rebuilt[0]}"
check(pathlib.Path(original[0]).name, pathlib.Path(original[0]))
check(pathlib.Path(rebuilt[0]).name, pathlib.Path(rebuilt[0]))
print("wheel validation OK: both wheels are pure python, "
      "same filename, no compiled binaries")
