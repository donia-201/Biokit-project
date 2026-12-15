
"""Safe REPL for BioKit Lab 1 and Lab 7 APIs."""

from __future__ import annotations

import ast

from . import lab1_dna as dna
from . import lab5_motif_score as motif
from . import lab7_rearrangements as rearrangements


# Lab 1 functions
LAB1_FUNCTIONS = (
    "complement",
    "reverse_complement",
    "gc_content",
    "hydrogen_bonds",
    "is_palindromic_site",
    "find_sites",
    "most_gc_rich_window",
    "parse_fasta",
    "storage_mb",
)

if hasattr(dna, "__all__"):
    lab1_functions = {
        name: getattr(dna, name) for name in dna.__all__
    }
else:
    lab1_functions = {
        name: getattr(dna, name) for name in LAB1_FUNCTIONS
    }


# Lab 5 functions
LAB5_FUNCTIONS = (
    "profile",
    "consensus",
    "score",
    "info_content",
    "greedy_motif_search",
    "brute_force_motif",
    "brute_force_motif_parallel",
)

lab5_functions = {
    name: getattr(motif, name) for name in LAB5_FUNCTIONS
}


# Lab 7 functions
LAB7_FUNCTIONS = (
    "reverse",
    "simple_reversal_sort",
    "bfs_distances",
    "pancake_sort",
)

lab7_functions = {
    name: getattr(rearrangements, name)
    for name in LAB7_FUNCTIONS
}


# All available functions
FUNCTIONS = {
    **lab1_functions,
    **lab5_functions,
    **lab7_functions,
}
FUNCTIONS.update({ "profile": motif.profile, "consensus": motif.consensus, "score": motif.score, "info_content": motif.info_content, "greedy_motif_search": motif.greedy_motif_search, "brute_force_motif": motif.brute_force_motif, "brute_force_motif_parallel": motif.brute_force_motif_parallel,})


class SafeEvaluator(ast.NodeVisitor):

    def __init__(self, variables):
        self.variables = variables

    def visit_Constant(self, node):
        if isinstance(node.value, (str, int, float, bool)) or node.value is None:
            return node.value
        raise ValueError("Unsupported literal")

    def visit_Name(self, node):
        if node.id in self.variables:
            return self.variables[node.id]

        if node.id in FUNCTIONS:
            return FUNCTIONS[node.id]

        raise ValueError(f"Unknown name: {node.id}")

    def visit_List(self, node):
        return [self.visit(x) for x in node.elts]

    def visit_Tuple(self, node):
        return tuple(self.visit(x) for x in node.elts)

    def visit_Call(self, node):
        if not isinstance(node.func, ast.Name) or node.func.id not in FUNCTIONS: raise ValueError("Only registered BioKit functions may be called")
        if node.keywords: raise ValueError("Keyword arguments are not supported in this REPL")
        return FUNCTIONS[node.func.id](*[self.visit(x) for x in node.args])
    def generic_visit(self, node): raise ValueError(f"Unsupported expression: {type(node).__name__}")
        if not isinstance(node.func, ast.Name) or node.func.id not in FUNCTIONS:
            raise ValueError("Only registered functions may be called")

        if node.keywords:
            raise ValueError("Keyword arguments are not supported in this REPL")

        function = FUNCTIONS[node.func.id]
        arguments = [self.visit(x) for x in node.args]

        return function(*arguments)

    def visit_Subscript(self, node):
        value = self.visit(node.value)
        index = self.visit(node.slice)
        return value[index]

    def generic_visit(self, node):
        raise ValueError(
            f"Unsupported expression: {type(node).__name__}"
        )


def _evaluate(expression, variables):
    tree = ast.parse(expression, mode="eval").body
    return SafeEvaluator(variables).visit(tree)


def main() -> None:
    variables = {}
        print("BioKit REPL (Labs 1, 5 and 7 enabled). Type help or quit.")

    while True:
        try:
            line = input("biotoolkit> ").strip()

        except (EOFError, KeyboardInterrupt):
            print()
            break

        if not line:
            continue

        if line in {"quit", "exit"}:
            break

        if line == "help":
            print("Commands: help, help <function>, ls, set name = expression, function(args), quit")
            print("Available functions:", ", ".join(FUNCTIONS))
                       print(
                "Commands: help, help <function>, ls, "
                "set name = expression, function(args), quit"
            )
            print("Lab 1 functions:", ", ".join(lab1_functions))
            print("Lab 5 functions:", ", ".join(FUNCTIONS))
            print("Lab 7 functions:", ", ".join(lab7_functions))
            continue

        if line.startswith("help "):
            name = line[5:].strip()

            if name in FUNCTIONS:
                print(FUNCTIONS[name].__doc__ or "No documentation")
            else:
                print(f"error: unknown command {name!r}. try 'help'.")

            continue

        if line == "ls":
            for name, value in variables.items():
                print(f"{name} = {value!r}")
            continue

        try:
            if line.startswith("set ") and "=" in line:
                left, expression = line[4:].split("=", 1)
                name = left.strip()

                if not name.isidentifier() or name in FUNCTIONS:
                    raise ValueError("Invalid or reserved variable name")

                variables[name] = _evaluate(expression.strip(), variables)
                print(repr(variables[name]))

            else:
                print(repr(_evaluate(line, variables)))

        except Exception as exc:
            print(f"error: {exc}")


if __name__ == "__main__":
    main()
