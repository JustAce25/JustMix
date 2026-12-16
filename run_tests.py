"""Minimal runner for environments without pytest:  python run_tests.py"""
import importlib, sys, traceback
sys.path.insert(0, "src"); sys.path.insert(0, "tests")
fails = 0
for modname in ("test_core", "test_cli"):
    mod = importlib.import_module(modname)
    for name in sorted(n for n in dir(mod) if n.startswith("test_")):
        try:
            getattr(mod, name)(); print("PASS", modname, name)
        except Exception:
            fails += 1; print("FAIL", modname, name); traceback.print_exc()
print(f"\n{fails} failure(s)")
sys.exit(1 if fails else 0)
