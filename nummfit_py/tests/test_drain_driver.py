"""The drain driver's decisions (scripts/drain_driver.py); no grid access."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
import drain_driver as dd  # noqa: E402


def inv(good, njobs, drain):
    return {"good": good, "njobs": njobs, "drain": [str(k) for k in drain]}


def test_first_round_submits_the_drain_list():
    sd = {"rounds": []}
    assert dd.decide_sample(sd, inv(181, 250, [12, 14, 16])) == ("submit", [12, 14, 16])


def test_nothing_to_drain_is_done():
    assert dd.decide_sample({"rounds": []}, inv(250, 250, []))[0] == "done"


def test_good_round_with_leftovers_drains_again():
    sd = {"rounds": [{"jobs": list(range(1, 101))}]}
    act, jobs = dd.decide_sample(sd, inv(245, 250, [3, 7, 9, 11, 50]))
    assert act == "submit" and jobs == [3, 7, 9, 11, 50]
    assert abs(sd["rounds"][-1]["result"]["ok_frac"] - 0.95) < 1e-12


def test_bad_round_stops():
    sd = {"rounds": [{"jobs": list(range(1, 101))}]}
    act, why = dd.decide_sample(sd, inv(170, 250, list(range(1, 31))))
    assert act == "stop" and "70 %" in why


def test_round_limit():
    sd = {"rounds": [{"jobs": [1, 2, 3]}] * dd.MAX_ROUNDS}
    sd["rounds"] = [dict(r) for r in sd["rounds"]]
    sd["rounds"][-1] = {"jobs": list(range(1, 21))}
    assert dd.decide_sample(sd, inv(249, 250, [5]))[0] == "done"


def test_stage_gate():
    invs = {"x": {"good": 240, "njobs": 250}, "y": {"good": 950, "njobs": 1000}}
    assert dd.decide_stage(["x", "y"], invs)[0] == "next"
    invs["y"]["good"] = 949
    act, why = dd.decide_stage(["x", "y"], invs)
    assert act == "stop" and "y 949/1000" in why


def test_cleanup_targets():
    t = 1_800_000_000
    q = [{"cluster": "1", "proc": 0, "status": 5, "holds": 1, "start": 0, "key": "1@s"},
         {"cluster": "1", "proc": 1, "status": 2, "holds": 1, "start": t - 600, "key": "1@s"},
         {"cluster": "1", "proc": 2, "status": 2, "holds": 0, "start": t - 7 * 3600, "key": "1@s"},
         {"cluster": "1", "proc": 3, "status": 2, "holds": 0, "start": t - 3600, "key": "1@s"},
         {"cluster": "1", "proc": 4, "status": 1, "holds": 0, "start": 0, "key": "1@s"},
         {"cluster": "9", "proc": 0, "status": 5, "holds": 1, "start": 0, "key": "9@s"}]   # not ours
    got = [(j["proc"], why.split()[0]) for j, why in dd.cleanup_targets(q, {"1"}, t)]
    assert got == [(0, "held"), (1, "released"), (2, "running")]


def test_parse_queue_and_submit():
    text = ("JOBSUBJOBID OWNER\n"
            "87741034 8 2 undefined 1796906845 jobsub01.fnal.gov#87741034.8#1796906680 87741034.8@jobsub01.fnal.gov x\n"
            "31223399 3 1 undefined undefined jobsub05.fnal.gov#31223399.3#1 31223399.3@jobsub05.fnal.gov x\n"
            "0 total; 0 completed, 0 removed, 0 idle, 0 running, 0 held, 0 suspended\n")
    q = dd.parse_queue(text)
    assert [(j["key"], j["proc"], j["status"], j["holds"], j["start"]) for j in q] == \
        [("87741034@jobsub01.fnal.gov", 8, 2, 0, 1796906845), ("31223399@jobsub05.fnal.gov", 3, 1, 0, 0)]
    sub = "Use job id 73034629.0@jobsub03.fnal.gov to retrieve output\n69 job(s) submitted to cluster 73034629.\n"
    assert dd.parse_submit(sub, 69) == ("73034629@jobsub03.fnal.gov", None)
    assert dd.parse_submit(sub, 70)[0] is None
    assert dd.parse_submit("ERROR: token", 5)[0] is None


def test_jobsub_error_drops_tracing_noise():
    text = ("ERROR:root:importing tracing\nTraceback (most recent call last):\n"
            '  File "/opt/jobsub_lite/lib/tracing.py", line 64, in <module>\n'
            '    collector_endpoint=os.environ["OTEL_EXPORTER_JAEGER_ENDPOINT"]\n'
            "KeyError: 'OTEL_EXPORTER_JAEGER_ENDPOINT'\n\n"
            "Error: NameError: jobsub_q needs -G group or $GROUP in the environment.\n"
            "Note: tracing not available here.\n")
    assert dd.jobsub_error(text) == "Error: NameError: jobsub_q needs -G group or $GROUP in the environment."
    assert dd.jobsub_error("") == "(no output)"


def test_inventory_rc():
    # step6_collect exits 2 when jobs remain to drain: that is the normal pre-drain state (2026-12-11 stop)
    assert dd.inventory_ok(2, True) and dd.inventory_ok(0, True) and dd.inventory_ok(1, True)
    assert not dd.inventory_ok(2, False) and not dd.inventory_ok(-9, True)


def test_token_due():
    t = 1_800_000_000
    assert dd.token_due(None, t)
    assert not dd.token_due(t - 60 * (dd.TOKEN_MIN - 1), t)
    assert dd.token_due(t - 60 * dd.TOKEN_MIN, t)


def test_token_not_renewed_in_dry_run(monkeypatch):
    calls = []
    monkeypatch.setattr(dd.subprocess, "run", lambda *a, **k: calls.append(a))
    d = dd.Driver.__new__(dd.Driver)
    d.a = type("A", (), {"dry": True})()
    d.tok_ok = d.tok_err = None
    d.token(force=True)
    assert calls == []
