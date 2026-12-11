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
    assert all(j["hold"] is None for j in q)
    # with the hold codes (as queried since entry 56): a held job and a running one
    text8 = ("31004043 1002 5 1 undefined 26 8 jobsub04.fnal.gov#31004043.1002#1 31004043.1002@jobsub04.fnal.gov x\n"
             "31004043 7 2 0 1796906845 undefined undefined jobsub04.fnal.gov#31004043.7#1 31004043.7@jobsub04.fnal.gov x\n")
    q8 = dd.parse_queue(text8)
    assert [(j["key"], j["proc"], j["status"], j["holds"], j["start"], j["hold"]) for j in q8] == \
        [("31004043@jobsub04.fnal.gov", 1002, 5, 1, 0, (26, 8)), ("31004043@jobsub04.fnal.gov", 7, 2, 0, 1796906845, None)]
    assert dd.cleanup_targets(q8, {"31004043"}, 1796906900)[0][1] == "held (HoldReasonCode 26, subcode 8)"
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


# ---- 2026-12-11, log entry 46: SAM-lookup failures, stagger, defer

def inv_f(good, njobs, drain, fail):
    d = inv(good, njobs, drain)
    d["fail"] = {str(k): v for k, v in fail.items()}
    d["at"] = "t"
    return d


def test_fail_class_from_log():
    from nummfit import ntuple as nt
    assert nt.fail_class("x\nCan't find any files matching 'D'. Aborting...\n") == "sam_nofiles"
    assert nt.fail_class("[ERROR] Server responded with an error: [3010] File not online. Staging not allowed.") == "offline"
    assert nt.fail_class("MakeNtuple: done") is None
    assert nt.parse_job_log("Can't find any files matching 'D'")["fail"] == "sam_nofiles"


def test_sam_failures_do_not_count_against_the_round():
    # mec_calibup round 1: 179 drained, 65 failed, all SAM lookups -> drain them again, no stop
    tried = list(range(1, 180))
    failed = tried[:65]
    sd = {"rounds": [{"jobs": tried}]}
    act, jobs = dd.decide_sample(sd, inv_f(185, 250, failed, {k: "sam_nofiles" for k in failed}))
    assert act == "submit" and jobs == failed
    r = sd["rounds"][-1]["result"]
    assert r["ok_frac"] == 1.0 and r["sam"] == 65 and r["classes"] == {"sam_nofiles": 65}


def test_offline_failures_still_stop_with_classes():
    # mec_llup: 80 SAM + 170 offline of 250 -> 0 % of the 170 judged -> stop, classes named
    tried = list(range(1, 251))
    fail = {k: ("sam_nofiles" if k <= 80 else "offline") for k in tried}
    act, why = dd.decide_sample({"rounds": [{"jobs": tried}]}, inv_f(0, 250, tried, fail))
    assert act == "stop" and "0 % of the 170" in why and "offline 170" in why and "sam_nofiles 80" in why
    assert "not load" not in why


def test_all_sam_round_does_not_stop():
    tried = list(range(1, 11))
    act, jobs = dd.decide_sample({"rounds": [{"jobs": tried}]}, inv_f(240, 250, tried, {k: "sam_nofiles" for k in tried}))
    assert act == "submit" and jobs == tried


def test_extra_rounds_only_for_sam_failures():
    rounds = [{"jobs": list(range(1, 21))} for _ in range(dd.MAX_ROUNDS)]
    # after MAX_ROUNDS: SAM failures are drained again (only they), other failures are left
    sd = {"rounds": [dict(r) for r in rounds]}
    act, jobs = dd.decide_sample(sd, inv_f(246, 250, [1, 2, 3, 4], {1: "sam_nofiles", 2: "sam_nofiles"}))
    assert act == "submit" and jobs == [1, 2]
    sd = {"rounds": [dict(r) for r in rounds]}
    assert dd.decide_sample(sd, inv_f(249, 250, [1], {}))[0] == "done"
    sd = {"rounds": [{"jobs": [1, 2]} for _ in range(dd.MAX_TOTAL_ROUNDS)]}
    assert dd.decide_sample(sd, inv_f(249, 250, [1], {1: "sam_nofiles"}))[0] == "done"


def test_waived_round_is_not_judged():
    tried = list(range(1, 251))
    sd = {"rounds": [{"jobs": tried, "waived": True}]}
    act, jobs = dd.decide_sample(sd, inv_f(0, 250, tried, {k: "offline" for k in tried}))
    assert act == "submit" and jobs == tried and "result" not in sd["rounds"][-1]


def test_has_cache_list(tmp_path):
    (tmp_path / "DEF_A.list").write_text("f1\n")
    assert dd.has_cache_list("DEF_A", str(tmp_path))
    assert not dd.has_cache_list("DEF_B", str(tmp_path))
    assert not dd.has_cache_list(None, str(tmp_path))


def test_active_samples_defer_and_leftovers():
    b = dd.STAGES[1][1]
    cur, late = dd.active_samples(1, {}, {"mec_llup"})
    assert "mec_llup" not in cur and len(cur) == len(b) - 1 and late == []
    st = {"mec_llup": {"done": False}, "mec_nominal": {"done": True}}
    cur, late = dd.active_samples(2, st, set())
    assert cur == ["nd_nominal"] and late == ["mec_llup"]
    assert dd.active_samples(2, st, {"mec_llup"})[1] == []
    assert dd.active_samples(len(dd.STAGES), st, set()) == ([], ["mec_llup"])


class _A:
    dry = False
    mail = None
    logs = []


def _driver(tmp_path, monkeypatch, state):
    import json
    monkeypatch.setattr(dd, "STATE_DIR", str(tmp_path))
    (tmp_path / "state.json").write_text(json.dumps(state))
    a = _A()
    return dd.Driver(a), a


def test_cycle_staggers_live_samples_and_skips_deferred(tmp_path, monkeypatch):
    samples = dd.STAGES[1][1]
    state = {"stage": 1, "samples": {}, "stopped": None, "removed": [], "created": "t", "defer": ["mec_llup"]}
    d, _ = _driver(tmp_path, monkeypatch, state)
    monkeypatch.setattr(d, "queue", lambda: [])
    monkeypatch.setattr(d, "original_clusters", lambda: {})
    monkeypatch.setattr(dd.nt, "read_snapshots", lambda: {s: {"defn": "D_" + s} for s in samples})
    monkeypatch.setattr(dd, "has_cache_list", lambda defn: False)      # all MEC: live SAM
    seen, subs = [], []
    monkeypatch.setattr(d, "inventory", lambda s: (seen.append(s), (inv_f(10, 250, [1, 2], {}), None))[1])
    monkeypatch.setattr(d, "submit", lambda s, jobs: subs.append(s) or True)
    assert d.cycle() is True
    first = [x for x in samples if x != "mec_llup"][:dd.STAGGER]
    assert subs == first and seen == first                              # STAGGER live submissions per cycle
    assert "mec_llup" not in d.state["samples"]                         # deferred: untouched
    log = (tmp_path / "driver.log").read_text()
    nxt = [x for x in samples if x != "mec_llup"][dd.STAGGER]
    assert f"{nxt}: waiting for the next cycle (staggered" in log


def test_cycle_gives_live_slots_to_fewest_rounds(tmp_path, monkeypatch):
    """Entry 53: re-drains of the first samples must not starve samples still on fewer rounds."""
    samples = [x for x in dd.STAGES[1][1] if x != "mec_llup"]
    st = {x: {"rounds": [{"jobs": [1], "cluster": f"{100 + i}@x"}] * (3 if i < 3 else 1), "done": False, "pending_submit": None,
              "last_inventory": None} for i, x in enumerate(samples)}
    state = {"stage": 1, "samples": st, "stopped": None, "removed": [], "created": "t", "defer": ["mec_llup"]}
    d, _ = _driver(tmp_path, monkeypatch, state)
    monkeypatch.setattr(d, "queue", lambda: [])
    monkeypatch.setattr(d, "original_clusters", lambda: {})
    monkeypatch.setattr(dd.nt, "read_snapshots", lambda: {s: {"defn": "D_" + s} for s in samples})
    monkeypatch.setattr(dd, "has_cache_list", lambda defn: False)
    monkeypatch.setattr(d, "inventory", lambda s: (inv_f(10, 250, [1, 2], {}), None))
    monkeypatch.setattr(dd, "decide_sample", lambda sd, inv: ("submit", [1, 2]))
    subs = []
    monkeypatch.setattr(d, "submit", lambda s, jobs: subs.append(s) or True)
    assert d.cycle() is True
    assert subs == samples[3:3 + dd.STAGGER]                            # the 1-round samples go first
    assert "deferred: mec_llup" in (tmp_path / "status.md").read_text()


def test_cycle_stage_passes_without_deferred(tmp_path, monkeypatch):
    samples = dd.STAGES[1][1]
    done = {s: {"rounds": [], "done": True, "pending_submit": None,
                "last_inventory": {"njobs": 250, "good": 250, "at": "t"}} for s in samples if s != "mec_llup"}
    state = {"stage": 1, "samples": done, "stopped": None, "removed": [], "created": "t", "defer": ["mec_llup"]}
    d, _ = _driver(tmp_path, monkeypatch, state)
    calls = []
    monkeypatch.setattr(d, "queue", lambda: calls.append(1) or ([] if len(calls) == 1 else None))
    monkeypatch.setattr(d, "original_clusters", lambda: {})
    monkeypatch.setattr(dd.nt, "read_snapshots", lambda: {})
    mails = []
    monkeypatch.setattr(d, "mail", lambda subj, body: mails.append((subj, body)))
    d.cycle()
    assert d.state["stage"] == 2
    assert mails[0][0] == "stage b passed" and "deferred (not drained, not in the gate): mec_llup" in mails[0][1]


def test_edit_state_defer_undefer_resume(tmp_path, monkeypatch):
    import json
    state = {"stage": 1, "samples": {"mec_llup": {"rounds": [{"jobs": [1], "cluster": "c"}], "done": False,
                                                  "pending_submit": None}},
             "stopped": {"reason": "x", "at": "t"}, "removed": [], "created": "t"}
    _driver(tmp_path, monkeypatch, state)
    a = _A()
    for cmd, logs in (("defer", ["mec_llup"]), ("resume", [])):
        a.cmd, a.logs = cmd, logs
        dd.edit_state(a)
    st = json.loads((tmp_path / "state.json").read_text())
    assert st["defer"] == ["mec_llup"] and st["stopped"] is None
    a.cmd, a.logs = "undefer", ["mec_llup"]
    dd.edit_state(a)
    st = json.loads((tmp_path / "state.json").read_text())
    assert st["defer"] == [] and st["samples"]["mec_llup"]["rounds"][-1]["waived"] is True
    a.cmd, a.logs = "defer", ["not_a_sample"]
    try:
        dd.edit_state(a)
        assert False
    except SystemExit:
        pass
