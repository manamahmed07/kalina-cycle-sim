from kalinasim.cli import main


def test_cli_runs(capsys):
    assert main(["--source-temp", "130", "--source-flow", "20"]) == 0
    out = capsys.readouterr().out
    assert "Thermal efficiency" in out and "Net electrical power" in out


def test_cli_reports_infeasible(capsys):
    assert main(["--p-high", "5"]) == 2
    assert "infeasible" in capsys.readouterr().err
