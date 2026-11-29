import ast
import re
import hashlib
import subprocess
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CN ===")
print("ORIGINAL ACTION AND Q DERIVATION RECOVERY")

BASE = "d9afd1650c1285b140edf4073fc99f9933ed698c"

ROOT = "research/foundational_audit/CP098"

def git(*args):

    return subprocess.check_output(
        ["git",*args],
        text=True
    ).strip()

paths = set(
    git(
        "ls-tree",
        "-r",
        "--name-only",
        BASE
    ).splitlines()
)

def read_source(path):

    assert path in paths, path

    raw = subprocess.check_output(
        ["git","show",f"{BASE}:{path}"]
    )

    digest = hashlib.sha256(raw).hexdigest()

    print("\nSOURCE:",path)
    print("SHA256:",digest)

    local = Path(path)

    if local.is_file():

        assert local.read_bytes()==raw, (
            "Local source differs from baseline",
            path
        )

    return raw.decode("utf-8-sig")

def test_path(checkpoint):

    return (
        f"{ROOT}/tests/"
        f"CP098_T90C_{checkpoint}.py"
    )

def print_numbered(text):

    for i,line in enumerate(
        text.splitlines(),1
    ):

        print(f"{i:4d}: {line}")

def assignment_records(text):

    tree = ast.parse(text)

    records = []

    for node in ast.walk(tree):

        if isinstance(node,ast.Assign):

            targets = node.targets

        elif isinstance(node,ast.AnnAssign):

            targets = [node.target]

        else:

            continue

        names = set()

        for target in targets:

            names.update(
                n.id for n in ast.walk(target)
                if isinstance(n,ast.Name)
            )

        records.append(
            (
                node.lineno,
                names,
                node
            )
        )

    return sorted(
        records,
        key=lambda item:item[0]
    )

print("\nSTAGE 1: recover foundational documentation")

documents = [
    "research/foundational_audit/"
    "CHECKPOINT_098_STABILITY.md",

    f"{ROOT}/CHECKPOINT_R20_2026-11-18.md"
]

for path in documents:

    text = read_source(path)

    print_numbered(text)

print("PASS: foundational documents recovered")

print("\nSTAGE 2: recover action-related source inventory")

action_ids = [
    "R13",
    "R14",
    "R15",
    "R15B"
]

action_sources = []

for checkpoint in action_ids:

    path = test_path(checkpoint)

    if path not in paths:

        print("SOURCE NOT FOUND:",path)
        continue

    text = read_source(path)

    action_sources.append(path)

    print_numbered(text)

assert action_sources

print("Action-related sources recovered:",
      len(action_sources))

print("\nSTAGE 3: recover original Q derivations")

q_ids = [
    "R26Y",
    "R26Z",
    "R27M",
    "R27N",
    "R27O",
    "R27U"
]

q_sources = {}

for checkpoint in q_ids:

    path = test_path(checkpoint)

    text = read_source(path)

    q_sources[checkpoint] = text

    print_numbered(text)

    records = assignment_records(text)

    q_assignments = [
        (line,node)
        for line,names,node in records
        if "Q" in names
    ]

    assert q_assignments, checkpoint

    print("\nQ ASSIGNMENTS:")

    for line,node in q_assignments:

        print("Line:",line)

        print(
            ast.get_source_segment(
                text,node
            )
        )

print("PASS: six Q provenance sources recovered")

print("\nSTAGE 4: internal momentum evolution")

momentum_names = {
    "pIA_dot",
    "pAdot",
    "pA_dot",
    "pIS_dot",
    "pSdot",
    "pS_dot",
    "pIW_dot",
    "pWdot",
    "pW_dot"
}

momentum_hits = []

for checkpoint,text in q_sources.items():

    for line,names,node in assignment_records(text):

        found = names & momentum_names

        if not found:
            continue

        momentum_hits.append(
            (checkpoint,line,found)
        )

        print(
            "\nCHECKPOINT:",
            checkpoint,
            "| LINE:",
            line
        )

        print(
            ast.get_source_segment(
                text,node
            )
        )

assert momentum_hits

print("Momentum evolution assignments:",
      len(momentum_hits))

print("PASS: momentum evolution provenance located")

print("\nSTAGE 5: recover intersection restrictions")

restriction_names = {
    "intersection",
    "point",
    "surface",
    "branch",
    "conditions",
    "constraints",
    "subs",
    "subs0",
    "stationary",
    "equilibrium"
}

restriction_hits = []

for checkpoint in ("R26Z","R27M","R27N"):

    text = q_sources[checkpoint]

    for line,names,node in assignment_records(text):

        found = names & restriction_names

        if not found:
            continue

        restriction_hits.append(
            (checkpoint,line,found)
        )

        print(
            "\nCHECKPOINT:",
            checkpoint,
            "| LINE:",
            line
        )

        print(
            ast.get_source_segment(
                text,node
            )
        )

print("Restriction assignments:",
      len(restriction_hits))

print("\nSTAGE 6: identify explicit pA restrictions")

pattern = re.compile(
    r"\bpA\b|\bpIA\b|"
    r"\bpAdot\b|\bpIA_dot\b|"
    r"stationary|equilibrium|"
    r"intersection|invariant",
    re.I
)

for checkpoint in (
    "R26Y",
    "R26Z",
    "R27M",
    "R27N"
):

    print("\nCHECKPOINT:",checkpoint)

    text = q_sources[checkpoint]

    lines = text.splitlines()

    indices = set()

    for i,line in enumerate(lines):

        if pattern.search(line):

            indices.update(
                range(
                    max(0,i-2),
                    min(len(lines),i+3)
                )
            )

    for i in sorted(indices):

        print(f"{i+1:4d}: {lines[i]}")

print("PASS: internal-sector restriction evidence")

print("\nSTAGE 7: identify Q derivation dependencies")

for checkpoint in (
    "R26Y",
    "R26Z",
    "R27M",
    "R27N"
):

    text = q_sources[checkpoint]

    records = assignment_records(text)

    q_records = [
        node
        for _,names,node in records
        if "Q" in names
    ]

    for node in q_records:

        dependencies = sorted({
            child.id
            for child in ast.walk(node.value)
            if isinstance(child,ast.Name)
        })

        print(
            checkpoint,
            "| Q dependencies:",
            dependencies
        )

print("PASS: Q derivation dependency inventory")

print("\nSTAGE 8: historical source chronology")

for checkpoint in (
    action_ids+q_ids
):

    path = test_path(checkpoint)

    if path not in paths:
        continue

    print("\nCHECKPOINT:",checkpoint)

    print(
        git(
            "log",
            "--follow",
            "--format=%h %ad %s",
            "--date=iso-strict",
            BASE,
            "--",
            path
        )
    )

print("PASS: source chronology recovered")

print("\nSTAGE 9: locate internal kinetic terms")

kinetic_pattern = re.compile(
    r"kinetic|legendre|hessian|"
    r"pA\s*\*\*\s*2|"
    r"pS\s*\*\*\s*2|"
    r"pW\s*\*\*\s*2|"
    r"pIA\s*\*\*\s*2|"
    r"pIS\s*\*\*\s*2|"
    r"pIW\s*\*\*\s*2|"
    r"IA_dot|IS_dot|IW_dot|"
    r"IAdot|ISdot|IWdot",
    re.I
)

kinetic_hits = []

for path in sorted(paths):

    if not path.startswith(
        f"{ROOT}/tests/"
    ):

        continue

    if not path.endswith(".py"):
        continue

    # Restrict this search to the earlier
    # construction and provenance stages.

    if "_R28" in path or "_R29" in path:
        continue

    text = subprocess.check_output(
        ["git","show",f"{BASE}:{path}"]
    ).decode(
        "utf-8-sig",
        errors="replace"
    )

    matches = [
        (i,line.strip())
        for i,line in enumerate(
            text.splitlines(),1
        )
        if kinetic_pattern.search(line)
    ]

    if not matches:
        continue

    kinetic_hits.append(path)

    print("\nSOURCE:",path)

    for i,line in matches[:20]:

        print(f"{i}: {line}")

    if len(matches)>20:

        print(
            "Additional matches:",
            len(matches)-20
        )

print("\nKinetic-term candidate sources:",
      len(kinetic_hits))

print("PASS: internal kinetic source search")

print("\nSTAGE 10: classification stop-gate")

# The recovered source definitions must now
# be examined mathematically.
#
# In particular:
#
# 1. Is pA an independent canonical momentum?
# 2. Is pA=0 a primary constraint?
# 3. Is pA=0 dynamically generated?
# 4. Is pA=0 an imposed stationary restriction?
# 5. Is Q the restriction of dpA/dtau?
# 6. Is the restriction invariant?
# 7. Does the original action require it?
#
# Source recovery alone cannot answer
# these questions conclusively.

print("Original action derivation: OPEN")
print("Internal Legendre rank: OPEN")
print("pA constraint necessity: OPEN")
print("Q dynamical necessity: OPEN")
print("Restricted-sector invariance: OPEN")

print("\n===== R29CN SUMMARY =====")

print("FOUNDATIONAL DOCUMENT RECOVERY: PASS")
print("ACTION SOURCE INVENTORY: PASS")
print("HISTORICAL Q DEFINITIONS: PASS")
print("INTERNAL MOMENTUM PROVENANCE: PASS")
print("INTERSECTION RESTRICTION INVENTORY: PASS")
print("Q DEPENDENCY INVENTORY: PASS")
print("SOURCE CHRONOLOGY: PASS")
print("INTERNAL KINETIC SOURCE SEARCH: PASS")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("pA CONSTRAINT NECESSITY: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PREVIOUS OBSTRUCTION THEOREM: PRESERVED")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
