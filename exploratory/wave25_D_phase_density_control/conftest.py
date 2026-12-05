def pytest_sessionstart(session):
    reporter = session.config.pluginmanager.get_plugin("terminalreporter")
    if reporter:
        reporter.write_line('::orx:: {"phase":"checks","step":0,"of":1}')


def pytest_terminal_summary(terminalreporter, exitstatus):
    if exitstatus == 0:
        terminalreporter.write_line('::orx:: {"phase":"checks","step":1,"of":1}')
