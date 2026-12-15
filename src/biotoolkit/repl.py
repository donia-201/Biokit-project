"""Small safe REPL for the currently implemented Lab 1 API."""
from __future__ import annotations
import ast
from . import lab1_dna as dna
from . import lab5_motif_score as motif
FUNCTIONS = {name: getattr(dna, name) for name in dna.__all__} if hasattr(dna, "__all__") else {
    name: getattr(dna, name) for name in ("complement", "reverse_complement", "gc_content", "hydrogen_bonds", "is_palindromic_site", "find_sites", "most_gc_rich_window", "parse_fasta", "storage_mb")
}
FUNCTIONS.update({ "profile": motif.profile, "consensus": motif.consensus, "score": motif.score, "info_content": motif.info_content, "greedy_motif_search": motif.greedy_motif_search, "brute_force_motif": motif.brute_force_motif, "brute_force_motif_parallel": motif.brute_force_motif_parallel,})

class SafeEvaluator(ast.NodeVisitor):
    def __init__(self, variables): self.variables = variables
    def visit_Constant(self, node):
        if isinstance(node.value, (str, int, float, bool)) or node.value is None: return node.value
        raise ValueError("Unsupported literal")
    def visit_Name(self, node):
        if node.id in self.variables: return self.variables[node.id]
        if node.id in FUNCTIONS: return FUNCTIONS[node.id]
        raise ValueError(f"Unknown name: {node.id}")
    def visit_List(self, node): return [self.visit(x) for x in node.elts]
    def visit_Tuple(self, node): return tuple(self.visit(x) for x in node.elts)
    def visit_Call(self, node):
        if not isinstance(node.func, ast.Name) or node.func.id not in FUNCTIONS: raise ValueError("Only registered BioKit functions may be called")
        if node.keywords: raise ValueError("Keyword arguments are not supported in this REPL")
        return FUNCTIONS[node.func.id](*[self.visit(x) for x in node.args])
    def generic_visit(self, node): raise ValueError(f"Unsupported expression: {type(node).__name__}")

def _evaluate(expression, variables): return SafeEvaluator(variables).visit(ast.parse(expression, mode="eval").body)

def main() -> None:
    variables = {}
    print("BioKit REPL (Labs 1 and 5 enabled). Type help or quit.")
    while True:
        try: line = input("biotoolkit> ").strip()
        except (EOFError, KeyboardInterrupt): print(); break
        if not line: continue
        if line in {"quit", "exit"}: break
        if line == "help":
            print("Commands: help, help <function>, ls, set name = expression, function(args), quit")
            print("Available functions:", ", ".join(FUNCTIONS))
            continue
        if line.startswith("help "):
            name = line[5:].strip()
            if name in FUNCTIONS: print(FUNCTIONS[name].__doc__ or "No documentation")
            else: print(f"error: unknown command {name!r}. try 'help'.")
            continue
        if line == "ls":
            for name, value in variables.items(): print(f"{name} = {value!r}")
            continue
        try:
            if line.startswith("set ") and "=" in line:
                left, expression = line[4:].split("=", 1); name = left.strip()
                if not name.isidentifier() or name in FUNCTIONS: raise ValueError("Invalid or reserved variable name")
                variables[name] = _evaluate(expression.strip(), variables)
                print(repr(variables[name]))
            else:
                print(repr(_evaluate(line, variables)))
        except Exception as exc:
            print(f"error: {exc}")

if __name__ == "__main__": main()
