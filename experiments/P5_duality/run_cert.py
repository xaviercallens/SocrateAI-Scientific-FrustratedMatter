"""Wrapper: run the copied FO certifier from_FO/cert_config.py (unchanged) with from_FO on sys.path (needed under -I).
Usage: python -I run_cert.py a config.json"""
import sys, os, runpy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "from_FO"))
sys.argv = [os.path.join(HERE, "from_FO", "cert_config.py")] + sys.argv[1:]
runpy.run_path(sys.argv[0], run_name="__main__")
