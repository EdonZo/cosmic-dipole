#!/bin/bash
# Cosmic-dipole Session Boot: pre-flight Brain context for the matter-dipole (Ellis-Baldwin) workflow.
# Fires on SessionStart in this project. No launchd, no cron — pure bootstrap.

BRAIN_URL="${BRAIN_URL:-http://localhost:8100}"
PROJECT="cosmic-dipole"
TMP=$(mktemp -d)
trap "rm -rf $TMP" EXIT

# Verify Brain reachable; if not, surface clearly but don't block the session.
if ! curl -sf --max-time 2 "$BRAIN_URL/health" > /dev/null 2>&1; then
    cat <<EOF
{"hookSpecificOutput": {"hookEventName": "SessionStart", "additionalContext": "=== BRAIN UNREACHABLE (cosmic-dipole) ===\nBrain API at $BRAIN_URL is not responding. Memory recall/store will fail until it is back.\nDebug: cd ~/Projects/brain && docker compose ps"}}
EOF
    exit 0
fi

curl -sf --max-time 4 "$BRAIN_URL/projects/$PROJECT" > "$TMP/stats.json" 2>/dev/null || echo '{}' > "$TMP/stats.json"

curl -sf --max-time 4 -X POST "$BRAIN_URL/projects/$PROJECT/search" \
    -H "Content-Type: application/json" \
    -d '{"query": "current research focus active hypothesis dataset survey", "limit": 3}' \
    > "$TMP/focus.json" 2>/dev/null || echo '{}' > "$TMP/focus.json"

curl -sf --max-time 4 -X POST "$BRAIN_URL/projects/$PROJECT/search" \
    -H "Content-Type: application/json" \
    -d '{"query": "survey selection systematic ecliptic galactic bias caveat", "limit": 3, "tags": ["caveat"]}' \
    > "$TMP/caveats.json" 2>/dev/null || echo '{}' > "$TMP/caveats.json"

curl -sf --max-time 4 -X POST "$BRAIN_URL/projects/$PROJECT/search" \
    -H "Content-Type: application/json" \
    -d '{"query": "null results lessons retractions methodology", "limit": 3, "tags": ["lesson"]}' \
    > "$TMP/lessons.json" 2>/dev/null || echo '{}' > "$TMP/lessons.json"

curl -sf --max-time 4 -X POST "$BRAIN_URL/projects/$PROJECT/search" \
    -H "Content-Type: application/json" \
    -d '{"query": "operational patterns discipline validation triad fitness pre-check cross-survey", "limit": 4, "tags": ["pattern"]}' \
    > "$TMP/patterns.json" 2>/dev/null || echo '{}' > "$TMP/patterns.json"

TMP=$TMP python3 <<'PYEOF'
import json, os

tmp = os.environ['TMP']

def load(name):
    try:
        with open(f"{tmp}/{name}.json") as f:
            return json.load(f)
    except Exception:
        return {}

stats = load('stats')
focus = load('focus')
caveats = load('caveats')
lessons = load('lessons')
patterns = load('patterns')

lines = ["=== COSMIC-DIPOLE SESSION BOOT (Brain pre-flight) ==="]

s = stats.get('stats', {})
if s:
    lines.append(f"Memory store: {s.get('total_memories',0)} memories | {s.get('total_accesses',0)} accesses")
else:
    lines.append("Memory store: empty (first session — populate canonical chain per CLAUDE.md s8 as you go)")

def dump_section(title, payload, limit=2):
    lines.append("")
    lines.append(f"-- {title} --")
    results = (payload.get('results') or [])[:limit]
    if not results:
        lines.append("(no results)")
        return
    for r in results:
        m = r.get('memory', {})
        c = (m.get('content') or '')[:220].replace('\n', ' ')
        conf = m.get('confidence', 0.5)
        mid = (m.get('id') or '')[:8]
        lines.append(f"[{conf:.0%} | {mid}] {c}")

dump_section("CURRENT RESEARCH FOCUS", focus, 2)
dump_section("SURVEY SELECTION CAVEATS / KNOWN BIAS", caveats, 2)
dump_section("LESSONS / NULL RESULTS", lessons, 2)
dump_section("OPERATIONAL PATTERNS", patterns, 4)

lines.append("")
lines.append("-- MANDATORY ACTIONS --")
lines.append("1. Acknowledge protocol: output \"[Cosmic-dipole Protocol acknowledged: Brain backbone, Ellis-Baldwin matter-dipole test, validation-triad discipline.]\"")
lines.append("2. Before any analysis: brain_recall the active hypothesis + dataset version pins + the frozen estimator constants.")
lines.append("3. Every dipole claim must apply the validation triad: pre-registration + injection-recovery + cross-survey cross-check + independent peer review.")
lines.append("4. FITNESS PRE-CHECK is mandatory before classifying any real-data survey arm (density-vs-ecliptic and density-vs-galactic-latitude slope below frozen thresholds).")
lines.append("5. Every finding ends with brain_remember (importance, tags, citations).")
lines.append("6. The dipole significance is the MC tail of the EXCESS over the kinematic prediction D_kin, not the raw dipole amplitude.")
lines.append("7. Reject any single-survey claim — require direction + amplitude consistency across >=2 independent surveys (and >=1 independent wavelength) before promoting above PRELIM.")
lines.append("8. NEVER invent a new verdict-table category at classification time — use the UNCLASSIFIED escape hatch.")
lines.append("9. Measure x (count slope) and adopt alpha (spectral index) per survey at the ACTUAL flux/mag limit, with incompleteness correction — never a borrowed literature default unstated.")

print(json.dumps({
    "hookSpecificOutput": {
        "hookEventName": "SessionStart",
        "additionalContext": "\n".join(lines)
    }
}))
PYEOF
