"""Source in GDB: source /path/to/tools/profiling/gdb_printers.py.

Reads GCC/libstdc++ layouts only. No inferior calls, evaluation or allocation.
Use `enable frame-filter global lmcas-math` to hide non-mathematical frames.
"""

import pathlib
import re
import sys

import gdb
import gdb.printing

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from math_stack import MATH_PATTERN


def contained(value):
    index = int(value["_M_index"])
    storage = value["_M_u"]
    for _ in range(index):
        storage = storage["_M_rest"]
    payload = value.type.strip_typedefs().template_argument(index)
    return storage["_M_first"].address.cast(payload.pointer()).dereference()

def unique_pointer(value):
    storage = value["_M_t"]["_M_t"]
    implementation = next(field for field in storage.type.fields() if field.is_base_class)
    storage = storage.cast(implementation.type)
    pointer = next(field for field in storage.type.fields()
        if field.is_base_class and str(field.type).startswith("std::_Head_base<0,"))
    return storage.cast(pointer.type)["_M_head_impl"]

class ExpressionPrinter:
    def __init__(self, value):
        self.value = value
        self.pointer = value["node_"]["_M_ptr"]

    def to_string(self):
        if not self.pointer:
            return "Expression(moved-from)"
        node = self.pointer.dereference()
        kind = str(node["kind"]).split("::")[-1]
        return "Expression(%s, nodes=%s, depth=%s)" % (kind, node["occurrences"], node["depth"])

    def children(self):
        if self.pointer:
            node = self.pointer.dereference()
            payload = contained(node["payload"])
            if int(node["kind"]) == 0:
                yield "number", payload
            elif int(node["kind"]) == 1:
                yield "name", payload["_M_dataplus"]["_M_p"]
            else:
                yield "children", contained(payload["children"]["storage_"])
                yield "metadata", contained(payload["metadata"])
                yield "precision", payload["precision"]


class NumberPrinter:
    def __init__(self, value):
        self.value = value

    def to_string(self):
        value = self.value
        infinity = int(value["infinity_"])
        if infinity:
            return "Number(-infinity)" if infinity < 0 else "Number(+infinity)"
        if not unique_pointer(value["numerator_"]) and int(value["precision_"]) == 0:
            return "Number(%s)" % value["small_"]
        return "Number(%s, precision=%s)" % (
            "integer" if bool(value["integral_"]) else "fraction", value["precision_"])

    def children(self):
        for name in ("small_", "precision_", "integral_", "infinity_"):
            yield name.rstrip("_"), self.value[name]
        for name in ("numerator_", "denominator_", "payload_"):
            pointer = unique_pointer(self.value[name])
            if pointer:
                yield name.rstrip("_"), pointer


class ConditionPrinter:
    def __init__(self, value):
        self.value = value

    def to_string(self):
        return "Condition(%s%s)" % (
            "" if bool(self.value["truth"]) else "not ", str(self.value["property"]).split("::")[-1])

    def children(self):
        yield "subject", self.value["subject"]
        scope = self.value["scope"]["_M_payload"]
        if bool(scope["_M_engaged"]):
            yield "scope", scope["_M_payload"]["_M_value"]


class OutcomePrinter:
    def __init__(self, value):
        self.state = value["state_"]

    def to_string(self):
        return "Outcome(%s)" % ("value" if int(self.state["_M_index"]) == 0 else "failure")

    def children(self):
        yield "value" if int(self.state["_M_index"]) == 0 else "failure", contained(self.state)


class MathFrameFilter:
    name = "lmcas-math"
    priority = 100
    enabled = False

    def filter(self, frames):
        matcher = re.compile(MATH_PATTERN)
        for frame in frames:
            if matcher.search(frame.inferior_frame().name() or ""):
                yield frame


def register():
    printers = gdb.printing.RegexpCollectionPrettyPrinter("lmcas")
    printers.add_printer("Expression", r"^lmcas::Expression$", ExpressionPrinter)
    printers.add_printer("Number", r"^lmcas::detail::Number$", NumberPrinter)
    printers.add_printer("Condition", r"^lmcas::semantics::Condition$", ConditionPrinter)
    printers.add_printer("Outcome", r"^lmcas::Outcome<.*>$", OutcomePrinter)
    gdb.printing.register_pretty_printer(None, printers, replace=True)
    gdb.frame_filters["lmcas-math"] = MathFrameFilter()


register()
