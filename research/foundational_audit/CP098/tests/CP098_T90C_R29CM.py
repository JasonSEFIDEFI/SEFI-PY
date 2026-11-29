import ast
import hashlib
import re
import subprocess
from pathlib import Path
from collections import defaultdict
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CM ===")
print("FOUNDATIONAL CONSTRAINT PROVENANCE")
print("SOURCE AND DERIVATION INVENTORY")

BASE = "d9afd1650c1285b140edf4073fc99f9933ed698c"

def git(*args):

    return subprocess.check_output(
        ["git",*args],
        text=True
    ).strip()

repo = Path(
    git("rev-parse","--show-toplevel")
)

folder = Path(__file__).resolve().parent

source = folder / "CP098_T90C_R27U.py"

relative = source.relative_to(repo).as_posix()

print("\nSTAGE 1: verify canonical source provenance")

assert source.is_file()

committed = subprocess.check_output(
    ["git","show",f"{BASE}:{relative}"],
    cwd=repo
)

local = source.read_bytes()

assert committed == local

digest = hashlib.sha256(local).hexdigest()

print("Canonical source =",relative)
print("Baseline =",BASE)
print("SHA256 =",digest)

print("PASS: canonical source matches published baseline")

text = local.decode("utf-8-sig")

tree = ast.parse(text)

lines = text.splitlines()

print("\nSTAGE 2: canonical assignment inventory")

targets = {
    "H","Hc","H_c","HT","H_T",
    "L","Lagrangian","action",
    "phi1","phi2",
    "chi","psi","theta",
    "A","B","D","Q",
    "p0","p1","P",
    "pA","pS","pW",
    "IA","IS","IW",
    "u","q"
}

assignments = defaultdict(list)

def target_names(node):

    if isinstance(node,ast.Name):
        return [node.id]

    if isinstance(node,(ast.Tuple,ast.List)):

        result = []

        for child in node.elts:
            result.extend(target_names(child))

        return result

    return []

for node in ast.walk(tree):

    if isinstance(node,ast.Assign):

        for target in node.targets:

            for name in target_names(target):

                assignments[name].append(
                    (node.lineno,node.value,node)
                )

    elif isinstance(node,ast.AnnAssign):

        for name in target_names(node.target):

            assignments[name].append(
                (node.lineno,node.value,node)
            )

for name in sorted(targets):

    records = sorted(
        assignments.get(name,[]),
        key=lambda item:item[0]
    )

    print("\nSYMBOL:",name)
    print("Assignment count:",len(records))

    for lineno,value,node in records:

        print("Line:",lineno)

        segment = ast.get_source_segment(
            text,node
        )

        print(segment)

        if value is not None:

            dependencies = sorted({
                item.id
                for item in ast.walk(value)
                if isinstance(item,ast.Name)
            })

            print("Dependencies:",dependencies)

for name in (
    "H","B","Q","phi1","phi2"
):

    assert assignments.get(name), (
        "Missing canonical assignment",
        name
    )

print("\nPASS: required canonical definitions located")

print("\nSTAGE 3: inspect Q definition context")

q_records = sorted(
    assignments["Q"],
    key=lambda item:item[0]
)

for lineno,value,node in q_records:

    first = max(1,lineno-20)

    last = min(
        len(lines),
        getattr(node,"end_lineno",lineno)+20
    )

    print(
        "\nQ context:",
        first,
        "through",
        last
    )

    for i in range(first,last+1):

        print(f"{i:5d}: {lines[i-1]}")

print("\nSTAGE 4: inspect canonical helper functions")

for node in ast.walk(tree):

    if isinstance(
        node,
        (ast.FunctionDef,ast.AsyncFunctionDef)
    ):

        name = node.name

        print(
            "FUNCTION:",
            name,
            "| line:",
            node.lineno
        )

        if re.search(
            r"bracket|poisson|constraint|hamilton|"
            r"legendre|moment|hessian|action|lagrang",
            name,
            re.I
        ):

            print(
                ast.get_source_segment(
                    text,node
                )
            )

print("\nSTAGE 5: dependency closure")

def dependency_closure(symbol):

    visited = set()
    pending = [symbol]

    while pending:

        current = pending.pop()

        if current in visited:
            continue

        visited.add(current)

        for _,value,_ in assignments.get(
            current,[]
        ):

            if value is None:
                continue

            names = {
                item.id
                for item in ast.walk(value)
                if isinstance(item,ast.Name)
            }

            pending.extend(
                name for name in names
                if name in assignments
                and name not in visited
            )

    return visited

for symbol in (
    "H","phi1","phi2",
    "chi","psi","theta",
    "A","B","D","Q"
):

    closure = dependency_closure(symbol)

    print(
        symbol,
        "=>",
        sorted(closure)
    )

print("PASS: static dependency inventory")

print("\nSTAGE 6: committed research inventory")

paths = git(
    "ls-tree",
    "-r",
    "--name-only",
    BASE
).splitlines()

research_paths = [
    path for path in paths
    if path.startswith("research/")
    and path.endswith(
        (".py",".md",".tex",".txt")
    )
    and "/logs/" not in path
]

print(
    "Committed research source count =",
    len(research_paths)
)

candidate_pattern = re.compile(
    r"lagrang|hamilton|dirac|constraint|"
    r"legendre|canonical|worldline|"
    r"action|foundational",
    re.I
)

candidates = [
    path for path in research_paths
    if candidate_pattern.search(path)
]

print(
    "Candidate foundational sources =",
    len(candidates)
)

print("\nSTAGE 7: locate original Q definitions")

q_pattern = re.compile(
    r"^\s*Q\s*(?::[^=]+)?=(?!=)"
)

q_sources = []

for path in research_paths:

    if not path.endswith(".py"):
        continue

    content = subprocess.check_output(
        ["git","show",f"{BASE}:{path}"],
        cwd=repo
    ).decode(
        "utf-8-sig",
        errors="replace"
    )

    matches = []

    for lineno,line in enumerate(
        content.splitlines(),1
    ):

        if q_pattern.search(line):

            matches.append(
                (lineno,line.strip())
            )

    if matches:

        q_sources.append(path)

        print("\nSOURCE:",path)

        for lineno,line in matches:

            print(
                f"{lineno}: {line}"
            )

assert relative in q_sources

print("\nQ definition sources =",len(q_sources))

print("PASS: committed Q source inventory")

print("\nSTAGE 8: action and constraint derivation search")

patterns = {
    "ACTION": re.compile(
        r"\b(action|lagrangian)\b",
        re.I
    ),
    "LEGENDRE": re.compile(
        r"\b(legendre|hessian)\b",
        re.I
    ),
    "PRIMARY": re.compile(
        r"primary constraint",
        re.I
    ),
    "SECONDARY": re.compile(
        r"secondary constraint",
        re.I
    ),
    "TOTAL_HAMILTONIAN": re.compile(
        r"total Hamiltonian|H_T\s*=",
        re.I
    ),
    "Q_PROVENANCE": re.compile(
        r"Q constraint|constraint Q|"
        r"Q preservation|Q\s*=\s*\{",
        re.I
    )
}

search_paths = [
    path for path in research_paths
    if path.endswith(
        (".md",".tex",".txt")
    )
]

results = defaultdict(list)

for path in search_paths:

    content = subprocess.check_output(
        ["git","show",f"{BASE}:{path}"],
        cwd=repo
    ).decode(
        "utf-8-sig",
        errors="replace"
    )

    for lineno,line in enumerate(
        content.splitlines(),1
    ):

        for category,pattern in patterns.items():

            if pattern.search(line):

                results[category].append(
                    (
                        path,
                        lineno,
                        line.strip()[:350]
                    )
                )

for category in patterns:

    matches = results[category]

    print("\nCATEGORY:",category)
    print("Total matches:",len(matches))

    # Report bounded excerpts.
    # Search results are leads, not proofs.

    for path,lineno,line in matches[:25]:

        print(f"{path}:{lineno}: {line}")

    if len(matches)>25:

        print(
            "Additional matches omitted:",
            len(matches)-25
        )

print("PASS: foundational source search")

print("\nSTAGE 9: canonical source history")

history = git(
    "log",
    "--follow",
    "--format=%h %ad %s",
    "--date=short",
    BASE,
    "--",
    relative
)

print(history)

print("\nSTAGE 10: classification stop-gate")

# A static assignment or dependency is not
# a proof that a constraint is necessary.
#
# A source search cannot establish the
# Legendre transformation or the complete
# Hamiltonian consistency algorithm.
#
# No classification is accepted here.

for name in (
    "phi1","phi2",
    "chi","psi","theta",
    "A","B","D","Q"
):

    print(
        name,
        "| provenance classification: OPEN"
    )

print("\n===== R29CM SUMMARY =====")

print("CANONICAL SOURCE INTEGRITY: PASS")
print("CANONICAL ASSIGNMENT INVENTORY: PASS")
print("STATIC DEPENDENCY INVENTORY: PASS")
print("COMMITTED Q SOURCE INVENTORY: PASS")
print("FOUNDATIONAL SOURCE SEARCH: PASS")
print("CANONICAL SOURCE HISTORY: RECORDED")
print("CONSTRAINT CLASSIFICATION: OPEN")
print("ORIGINAL ACTION RECONSTRUCTION: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PREVIOUS OBSTRUCTION THEOREM: PRESERVED")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
