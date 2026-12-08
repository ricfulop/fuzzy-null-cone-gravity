"""Use the track's own test root and treat all warnings as errors."""

def pytest_configure(config):
    config.addinivalue_line("filterwarnings", "error")
