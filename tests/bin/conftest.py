"""pytest setup for the tests of the pipeline's Python scripts (bin/): put bin/ and this folder on the path."""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "bin"))
sys.path.insert(0, HERE)


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: the 100-seed simulation tests (deselect with -m 'not slow')")
