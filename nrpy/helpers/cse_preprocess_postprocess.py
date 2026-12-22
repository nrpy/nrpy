# nrpy/helpers/cse_preprocess_postprocess.py
"""
Prepare expressions for common subexpression elimination (CSE) and simplify its output.

Before SymPy runs CSE, cse_preprocess() names rational coefficients and can
factor them out of sums. is_generated_constant_name() checks for name collisions.

SymPy returns temporary assignments and reduced expressions that use them.
cse_postprocess() inlines constants and inexpensive expressions and drops
unused assignments. sort_cse_output_deterministically() orders the remaining
assignments by dependency and renames their temporaries.

Author: Ken Sible
        ksible *at* outlook *dot* com
"""

# Step P1: Import SymPy and NRPy's mutable expression tree.
from collections import OrderedDict
from typing import AbstractSet, Dict, List, Set, Tuple, Union, cast

import sympy as sp  # SymPy: The Python computer algebra package upon which NRPy depends

from nrpy.helpers.expr_tree import ExprTree


def is_generated_constant_name(name: str, prefix: str) -> bool:
    """
    Check whether a name is one that cse_preprocess() or SIMD code generation may declare.

    Generated names are <prefix>_Integer_N, <prefix>_Rational_N_M and
    <prefix>_NegativeOne_. SIMD code also uses these names with a leading "dbl".

    :param name: Name to check.
    :param prefix: Prefix passed to cse_preprocess().
    :return: True if the name has the form of a generated constant.

    Doctests:
    >>> is_generated_constant_name("FD_Rational_1_2", "FD"), is_generated_constant_name("dbl_Integer_2", "")
    (True, True)
    >>> is_generated_constant_name("_Integer_x", ""), is_generated_constant_name("tmp0", "")
    (False, False)
    >>> is_generated_constant_name("dbl_Integer_2", "dbl"), is_generated_constant_name("dbldbl_Integer_2", "dbl")
    (True, True)
    >>> is_generated_constant_name("_Integer_2", "dbl")
    False
    >>> names = ["_NegativeOne_", "_NegativeOne", "_Rational_1_x", "_Rational_1_2_3"]
    >>> [is_generated_constant_name(name, "") for name in names]
    [True, False, False, False]
    """
    # Step 1: Strip the prefix for a generated constant or its SIMD backing value.
    if name.startswith(prefix + "_"):
        suffix = name[len(prefix) + 1 :]
    elif name.startswith("dbl" + prefix + "_"):
        suffix = name[len(prefix) + 4 :]
    else:
        return False

    # Step 2: Match the full suffix so names such as _Integer_x remain available.
    fields = suffix.split("_")
    return (
        suffix == "NegativeOne_"
        or (fields[0] == "Integer" and len(fields) == 2 and fields[1].isdecimal())
        or (
            fields[0] == "Rational"
            and len(fields) == 3
            and fields[1].isdecimal()
            and fields[2].isdecimal()
        )
    )


def cse_preprocess(
    expr_list: Union[
        sp.Basic,
        List[sp.Basic],
    ],
    # expecting either a single sympy expression or a list of sympy expressions
    prefix: str = "",  # this string prefix will be used for variable names (i.e. rational symbols)
    declare_neg1_as_symbol: bool = False,  # if true, declares a symbol for negative one (i.e. _NegativeOne_)
    factor: bool = True,  # if true, performs partial factorization (excluding negative symbol)
    negative: bool = False,  # if true, includes negative symbol in partial factorization
    debug: bool = False,  # if true, back-substitutes and checks difference for debugging
) -> Tuple[
    List[sp.Basic],
    Dict[sp.Basic, sp.Rational],
]:  # returns a tuple of modified sympy expression(s) and a dictionary mapping symbols to rational numbers
    """
    Replace rational coefficients with symbols before CSE.

    Each expression reuses its own rewritten subexpressions. All expressions
    share the same ordered mapping from generated symbols to rational values.
    Optional passes collect common factors and check the result by substitution.

    :param expr_list: A single expression or a list of expressions to preprocess.
    :param prefix: Prefix for generated symbol names.
    :param declare_neg1_as_symbol: If True, declares -1 as a symbol for reuse.
    :param factor: If True, performs partial factorization on the expressions.
    :param negative: If True, includes the negative symbol in the partial factorization.
    :param debug: If True, checks that the substitution doesn't change the expression value.
    :return: A tuple of the modified expression(s) and a dictionary mapping new symbols to their rational equivalents.

    :raises ValueError: If an input symbol is spelled like a generated constant (e.g., `_Integer_2`),
        or if `debug` is True and the substitution results in a change of the expression value.

    Doctests:
    >>> from sympy.abc import x, y, z
    >>> expr = -x/12 - y/12 + z
    >>> newexpr, odict = cse_preprocess(expr, debug=True)
    >>> print(newexpr, list(odict.keys()), list(odict.values()))
    [_Rational_1_12*(-x - y) + z] [_Rational_1_12] [1/12]

    >>> newexpr, odict = cse_preprocess(expr, declare_neg1_as_symbol=True, debug=True)
    >>> print(newexpr, list(odict.keys()), list(odict.values()))
    [_Rational_1_12*(_NegativeOne_*x + _NegativeOne_*y) + z] [_Rational_1_12, _NegativeOne_] [1/12, -1]

    >>> newexpr, odict = cse_preprocess(expr, declare_neg1_as_symbol=True, negative=True, debug=True)
    >>> print(newexpr, list(odict.keys()), list(odict.values()))
    [_NegativeOne_*_Rational_1_12*(x + y) + z] [_Rational_1_12, _NegativeOne_] [1/12, -1]

    >>> newexpr, odict = cse_preprocess(expr, factor=False, debug=True)
    >>> print(newexpr, list(odict.keys()), list(odict.values()))
    [(-_Rational_1_12)*x + (-_Rational_1_12)*y + z] [_Rational_1_12] [1/12]

    Share a prefixed coefficient across expressions without modifying the input
    list. A collision in a later expression must also be detected.

    >>> inputs = [x/2, y/2 + 3*z]
    >>> out, constants = cse_preprocess(inputs, prefix="FD", debug=True)
    >>> out, list(constants.items())
    ([FD_Rational_1_2*x, FD_Integer_3*z + FD_Rational_1_2*y], [(FD_Rational_1_2, 1/2), (FD_Integer_3, 3)])
    >>> inputs
    [x/2, y/2 + 3*z]
    >>> cse_preprocess([x/2, sp.Symbol("dblFD_Rational_1_2")], prefix="FD")
    Traceback (most recent call last):
        ...
    ValueError: Input symbol dblFD_Rational_1_2 has the name of a constant generated by cse_preprocess.

    Collect common factors inside a function and fold an unevaluated odd
    power of -1 when it multiplies a sum.

    >>> from sympy import exp
    >>> expr = exp(3*x + 3*y)
    >>> newexpr, odict = cse_preprocess(expr, debug=True)
    >>> print(newexpr, list(odict.keys()), list(odict.values()))
    [exp(_Integer_3*(x + y))] [_Integer_3] [3]

    >>> odd = sp.Pow(-1, 3, evaluate=False)
    >>> expr = sp.Mul(odd, 3*x + 3*y, evaluate=False)
    >>> newexpr, odict = cse_preprocess(expr, declare_neg1_as_symbol=True, debug=True)
    >>> print(newexpr, list(odict.keys()), list(odict.values()))
    [_Integer_3*_NegativeOne_*(x + y)] [_NegativeOne_, _Integer_3] [-1, 3]

    Distinct substitutions can compare equal in SymPy. Check their evaluated
    values and the order in which their constants are declared.

    >>> u, v = sp.symbols("_2 _3")
    >>> subs = [sp.Subs(x + v, x, 2), sp.Subs(x + u, x, 3)]
    >>> out, constants = cse_preprocess(sp.Tuple(*subs), factor=False)
    >>> [e.xreplace(constants).doit().subs({u: 10, v: 20}) for e in out[0]]
    [22, 13]
    >>> list(constants.items())
    [(_Integer_2, 2), (_Integer_3, 3)]

    RootSum reconstructs its polynomial when SymPy requests its arguments.
    Check the coefficients after restoring the generated constants.

    >>> polys = [x**5 + y*x + k for k in (2, 3, 4)]
    >>> roots = [sp.RootSum(p, sp.Lambda(x, sp.exp(x)), x, auto=False) for p in polys]
    >>> out, constants = cse_preprocess(sp.Tuple(*roots), factor=False)
    >>> [r.poly.as_expr(x).xreplace(constants) for r in out[0]]
    [x**5 + x*y + 2, x**5 + x*y + 3, x**5 + x*y + 4]
    >>> list(constants.values())
    [2, 3, 4]

    A shared power must fold each time it appears. Keep the base and
    exponent of other powers literal even when the coefficient is shared.

    >>> even = sp.Pow(-1, 2, evaluate=False)
    >>> exprs = [sp.Tuple(even, 2*x, x**2, 2**x, odd, even, (-1)**z), even]
    >>> out, constants = cse_preprocess(exprs, factor=False, declare_neg1_as_symbol=True)
    >>> out
    [(_Integer_1, _Integer_2*x, x**2, 2**x, _NegativeOne_, _Integer_1, _NegativeOne_**z), _Integer_1]
    >>> list(constants.items())
    [(_NegativeOne_, -1), (_Integer_2, 2), (_Integer_1, 1)]
    """
    # Step 1: Accept a single expression or a list. Build a separate result
    # list so debug mode can compare each result with the original expression.
    if not isinstance(expr_list, list):
        expr_list = [expr_list]

    processed: List[sp.Basic] = []

    # Step 1.a: Reject names that could make an input symbol indistinguishable
    # from a generated constant or its SIMD backing value.
    for expr in expr_list:
        for symbol in expr.atoms(sp.Symbol):
            if is_generated_constant_name(symbol.name, prefix):
                raise ValueError(
                    f"Input symbol {symbol.name} has the name of a constant generated by cse_preprocess."
                )

    # Step 2: Share coefficient symbols across the list. Give -1 its own
    # symbol so that collecting signs can be controlled separately.
    _NegativeOne_ = sp.Symbol(prefix + "_NegativeOne_")

    # Step 2.a: Map each generated symbol to its exact value in declaration
    # order. The caller uses this mapping to emit the constant declarations.
    symbol_to_Rational_dict: Dict[sp.Basic, sp.Rational] = OrderedDict()

    # Step 2.b: Look up a coefficient by magnitude to reuse its symbol.
    map_rat_to_sym: Dict[sp.Rational, sp.Expr] = {}

    # Step 3: Decide how to represent a rational number at its current position.
    def _replace_rational(node: sp.Rational, in_power: bool) -> sp.Expr:
        """
        Register a coefficient's magnitude before its sign in traversal order.

        :param node: Rational constant in the input expression.
        :param in_power: Whether the constant is a power's base or exponent.
        :return: Generated symbol, signed product, or unchanged literal.
        """
        # Step 3.a: Handle -1 even in powers so that (-1)**n can be folded later.
        # Leave other rational bases and exponents literal.
        if node == sp.S.NegativeOne:
            if declare_neg1_as_symbol:
                symbol_to_Rational_dict[_NegativeOne_] = sp.S.NegativeOne
                return _NegativeOne_
            return node
        if in_power:
            return node

        # Step 3.b: Register the magnitude once, so 2/3 and -2/3 share a symbol.
        value = abs(node)
        repl = map_rat_to_sym.get(value)
        if repl is None:
            # Encode an integer as _Integer_p and a fraction p/q as _Rational_p_q.
            p, q = value.p, value.q
            name = f"{prefix}_Rational_{p}_{q}" if q != 1 else f"{prefix}_Integer_{p}"
            repl = sp.Symbol(name)
            symbol_to_Rational_dict[repl] = value
            map_rat_to_sym[value] = repl

        # Step 3.c: Attach the sign last. For a new coefficient such as -2/3,
        # this registers the symbol for 2/3 before the symbol for -1.
        if node < 0:
            return sp.Mul(
                _replace_rational(sp.S.NegativeOne, False), repl, evaluate=False
            )
        return repl

    # Step 4: Rewrite each shared subexpression once and flag powers of -1.
    needs_power_pass: bool

    def _replace_constants(node: sp.Basic, in_power: bool = False) -> sp.Basic:
        """
        Replace constants once per shared subexpression.

        :param node: Input expression or subexpression.
        :param in_power: Whether the parent is a power.
        :return: Expression with rational constants replaced by symbols.
        """
        nonlocal needs_power_pass

        # Step 4.a: Check leaves before consulting the cache. In 2*x + x**2 + 2**x,
        # only the coefficient of x should become a symbol.
        if isinstance(node, sp.Rational):
            return _replace_rational(node, in_power)
        if not node.args:
            return node

        # Step 4.b: Match nodes by identity. Distinct SymPy Subs objects can compare
        # equal even when their substitution values differ.
        node_id = id(node)
        cached = rewritten.get(node_id)
        if cached is not None:
            return cached[1]

        # Step 4.c: Rebuild each parent from its rewritten arguments. Preserve the
        # input grouping with evaluate=False where the constructor allows it,
        # as in ExprTree.reconstruct().
        is_power = node.func == sp.Pow
        args = [_replace_constants(arg, is_power) for arg in node.args]
        result: sp.Basic
        try:
            result = node.func(*args, evaluate=False)
        except TypeError:
            result = node.func(*args)

        # Step 4.d: Defer folding until all coefficients in this expression have
        # been registered. An even power can introduce a new symbol for 1.
        if (
            result.func == sp.Pow
            and result.args[0] == _NegativeOne_
            and isinstance(result.args[1], sp.Integer)
        ):
            needs_power_pass = True

        # Step 4.e: Keep the original node alive alongside its replacement. RootSum
        # can create temporary arguments whose IDs Python could otherwise reuse.
        rewritten[node_id] = node, result
        return result

    # Step 5: Rewrite each expression, then apply the requested factoring
    # and consistency checks before moving to the next expression.
    for original_expr in expr_list:
        # Step 5.a: Start each expression with an empty cache and no pending powers.
        rewritten: Dict[int, Tuple[sp.Basic, sp.Basic]] = {}
        needs_power_pass = False
        expr = _replace_constants(original_expr)

        # Step 5.b: Skip the mutable tree when the recursive rewrite is sufficient.
        if not (factor or negative or needs_power_pass or debug):
            processed.append(expr)
            continue
        tree = ExprTree(expr)

        # Step 5.c: Factor the first argument of each function. For example,
        # exp(3*x + 3*y) becomes exp(_Integer_3*(x + y)). This exposes x + y
        # to CSE before SymPy chooses which subexpressions to reuse.
        if factor:
            # Leave _NegativeOne_ for Step 5.e, even when factor=True.
            var_set = [var for var in symbol_to_Rational_dict if var != _NegativeOne_]

            for subtree in tree.preorder():
                if (
                    isinstance(subtree.expr, sp.Function)
                    and subtree.children
                    and isinstance(subtree.children[0].expr, sp.Expr)
                ):
                    arg = subtree.children[0]
                    for var in var_set:
                        if var in arg.expr.free_symbols:
                            arg.expr = sp.collect(arg.expr, var)
                    tree.build(arg)

            # Step 5.d: Reconstruct the expression with the factored arguments,
            # then collect common coefficients across the whole expression.
            expr = tree.reconstruct()

            # collect() is expensive on large expressions. Skip coefficients
            # that occur only in other expressions in the input list.
            free_symbols = expr.free_symbols
            needed_var_set: List[sp.Basic] = []
            for var in var_set:
                if var in free_symbols:
                    needed_var_set += [var]
            expr = sp.collect(expr, needed_var_set)
            tree.root.expr = expr
            tree.build(tree.root)

        # Step 5.e: Collect the negative-one symbol inside functions and then
        # across the whole expression.
        if negative:
            for subtree in tree.preorder():
                if (
                    isinstance(subtree.expr, sp.Function)
                    and subtree.children
                    and isinstance(subtree.children[0].expr, sp.Expr)
                ):
                    arg = subtree.children[0]
                    arg.expr = sp.collect(arg.expr, _NegativeOne_)
                    tree.build(arg)
            expr = sp.collect(tree.reconstruct(), _NegativeOne_)
            tree.root.expr = expr
            tree.build(tree.root)

        # Step 5.f: Reduce integer powers of the negative-one symbol by parity.
        # An even exponent gives 1 and an odd exponent gives -1.
        if declare_neg1_as_symbol:
            changed_expr = False
            _One_ = sp.Symbol(prefix + "_Integer_1")
            for subtree in tree.preorder():
                subexpr = subtree.expr
                if subexpr.func == sp.Pow:
                    base, exponent = subexpr.args[0], subexpr.args[1]
                    if base == _NegativeOne_ and isinstance(exponent, sp.Integer):
                        if exponent % 2 == 0:
                            subtree.expr = _One_
                            if map_rat_to_sym.get(sp.S.One) is None:
                                symbol_to_Rational_dict[_One_] = sp.S.One
                                map_rat_to_sym[sp.S.One] = _One_
                        else:
                            subtree.expr = _NegativeOne_
                        tree.build(subtree)
                        changed_expr = True
            if changed_expr:
                expr = tree.reconstruct()

        # Step 5.g: Replace any literal 1 left after factoring, including exponents.
        if factor or negative:
            _One_ = sp.Symbol(prefix + "_Integer_1")
            for subtree in tree.preorder():
                if subtree.expr == sp.S.One:
                    subtree.expr = _One_
            tmp_expr = tree.reconstruct()
            if tmp_expr != expr:
                if map_rat_to_sym.get(sp.S.One) is None:
                    symbol_to_Rational_dict[_One_], map_rat_to_sym[sp.S.One] = (
                        sp.S.One,
                        _One_,
                    )
                    subtree.expr = _One_
                expr = tmp_expr

        # Step 5.h: In debug mode, restore the rational values in a separate tree
        # and check that the difference from the input simplifies to zero.
        if debug:

            # Only generated constants have entries in the mapping. Leave
            # the original variables and gridfunctions symbolic.
            def lookup_rational(arg: sp.Basic) -> sp.Basic:
                if isinstance(arg, sp.Symbol):
                    arg = symbol_to_Rational_dict.get(arg, arg)
                return arg

            # Back-substitute in a copy so the returned expression still
            # refers to the generated constants.
            debug_tree = ExprTree(expr)

            for subtree in debug_tree.preorder():
                subexpr = subtree.expr
                if subexpr.func == sp.Symbol:
                    subtree.expr = lookup_rational(subexpr)
            debug_expr = cast(sp.Expr, debug_tree.reconstruct())

            # Factoring can change the expression tree without changing its
            # value, so simplify the difference before testing it against zero.
            if sp.simplify(cast(sp.Expr, original_expr) - debug_expr) != 0:
                raise ValueError(
                    "Debugging error: Difference in expressions is non-zero."
                )

        processed.append(expr)

    # Step 6: Break the recursive references so the last cache is released on return.
    del _replace_constants, _replace_rational
    return processed, symbol_to_Rational_dict


def cse_postprocess(
    cse_output: Tuple[List[Tuple[sp.Symbol, sp.Expr]], List[sp.Expr]],
) -> Tuple[List[Tuple[sp.Symbol, sp.Expr]], List[sp.Expr]]:
    """
    Simplify the temporary assignments and reduced expressions returned by SymPy CSE.

    Treat explicit scalar assignments as temporaries, propagate constants and
    order assignments by dependency. Inline inexpensive expressions before
    tracing which assignments the outputs still need.

    :param cse_output: Pairs of temporary symbols and their definitions, followed by the reduced expressions.
    :return: The retained assignments in dependency order and the updated reduced expressions.

    Doctests:
    >>> from sympy.abc import a, b, c, x, y, z

    Propagate a = 2 through b = 4 and c = 0, including the use of c in cos(c).

    >>> chain = [(a, 2), (b, a**2), (c, b - 2*a)]
    >>> cse_postprocess((chain, [c + b, sp.cos(c) - a]))
    ([], [4, -1])

    The explicit scalar assignment depends on b, which depends on a. Put
    them in evaluation order and discard the unused definition of c.
    Both input lists must remain unchanged.

    >>> flux = sp.Symbol("flux")
    >>> definitions = [(b, a**3), (c, sp.exp(y)), (a, sp.sin(x))]
    >>> outputs = [sp.Eq(flux, sp.cos(b)), flux + b]
    >>> cse_postprocess((definitions, outputs))
    ([(a, sin(x)), (b, a**3), (flux, cos(b))], [b + flux])
    >>> definitions, outputs
    ([(b, a**3), (c, exp(y)), (a, sin(x))], [Eq(flux, cos(b)), b + flux])

    Inline two-term sums, products and squares used twice. Keep a three-term
    sum, a three-factor product and a cube even if each is used only once.

    >>> cheap = [(a, x + 3), (b, 3*y), (c, z**2)]
    >>> cse_postprocess((cheap, [a, b, c, sp.cos(a + b + c)]))
    ([], [x + 3, 3*y, z**2, cos(x + 3*y + z**2 + 3)])
    >>> costly = [(a, x + y + 3), (b, 3*x*y), (c, z**3)]
    >>> cse_postprocess((costly, [a + b + c]))
    ([(a, x + y + 3), (b, 3*x*y), (c, z**3)], [a + b + c])

    Count every use, whether it appears in an output or in another
    assignment. Three uses of x*y require a temporary.

    >>> cse_postprocess(([(a, x*y)], [a + sp.sin(a), sp.cos(a)]))
    ([(a, x*y)], [a + sin(a), cos(a)])
    >>> cse_postprocess(([(a, x*y), (b, a + sp.sin(a))], [a + b]))
    ([(a, x*y), (b, a + sin(a))], [a + b])

    A sign change can still be inlined at all three uses.

    >>> expr = -x + sp.exp(-x) + sp.log(-x)
    >>> cse_pre = cse_preprocess(expr, declare_neg1_as_symbol=True)
    >>> cse_out = sp.cse(cse_pre[0])
    >>> cse_postprocess(cse_out)
    ([], [_NegativeOne_*x + exp(_NegativeOne_*x) + log(_NegativeOne_*x)])
    """
    # Step 1: Copy both lists so that inlining preserves the caller's CSE output.
    replaced, reduced = cse_output
    replaced, reduced = replaced[:], reduced[:]

    # Step 2: Move explicit SCALAR_TMP assignments into the list of temporaries.
    # The caller supplies these assignments as sp.Eq(lhs, rhs). Treat them
    # like the (symbol, expression) pairs that SymPy chose during CSE.
    reduced2 = []
    for element in reduced:
        if isinstance(element, sp.Equality):
            replaced += [(element.lhs, element.rhs)]
        else:
            reduced2 += [element]
    reduced = reduced2

    # Step 3: Substitute constant temporaries into the remaining assignments and
    # outputs. Repeat because a substitution can make another assignment constant.
    while True:
        constant_repls = [
            (sym, expr)
            for sym, expr in replaced
            if not getattr(expr, "free_symbols", set())
        ]
        if not constant_repls:
            break  # No more constant replacements to process
        for sym, expr in constant_repls:
            # Step 3.a: Drop the constant's own definition and substitute its
            # value into every other temporary that depends on it.
            new_replaced = []
            for s, e in replaced:
                if s != sym:
                    new_e = e.xreplace({sym: expr})
                    new_replaced.append((s, new_e))
            replaced = new_replaced

            # Step 3.b: Substitute the same value into the reduced expressions.
            reduced = [r.xreplace({sym: expr}) for r in reduced]

    # Step 4: Order assignments so each temporary is defined before its first use.
    # Index the unresolved assignments by name so that a free symbol can
    # be checked against all remaining temporaries in one lookup.
    lookup = {}
    for repl in replaced:
        lookup[str(repl[0])] = repl
    replaced2 = []

    # Step 4.a: Emit assignments whose dependencies are already available.
    # Defer the others until the next pass.
    while len(lookup) > 0:
        new_lookup = {}
        for repl in lookup.values():
            found = False
            for free_sym in repl[1].free_symbols:
                if str(free_sym) in lookup:
                    found = True
                    break
            if found:
                # At least one dependency is still in lookup. Defer this
                # assignment until all of its dependencies have been ordered.
                new_lookup[str(repl[0])] = repl
            else:
                replaced2 += [repl]

        # Step 4.b: Each pass must resolve at least one assignment.
        assert len(new_lookup) < len(lookup)
        lookup = new_lookup

    # Step 4.c: Check that every assignment from Step 3 survived the sort.
    assert len(replaced) == len(replaced2)
    replaced = replaced2

    # Step 5: Inline simple expressions in later assignments and in the outputs.
    i = 0
    while i < len(replaced):
        sym, expr = replaced[i]
        args = expr.args

        # Step 5.a: Inline a symbol multiplied by -1 or by a factor containing
        # the generated _NegativeOne_ name.
        if (
            expr.func == sp.Mul
            and len(expr.args) == 2
            and any(
                a1.func == sp.Symbol
                and (a2 == sp.S.NegativeOne or "_NegativeOne_" in str(a2))
                for a1, a2 in [args, reversed(args)]
            )
        ):
            for k in range(i + 1, len(replaced)):
                if sym in replaced[k][1].free_symbols:
                    replaced[k] = (replaced[k][0], replaced[k][1].xreplace({sym: expr}))
            for k, element in enumerate(reduced):
                if sym in element.free_symbols:
                    reduced[k] = reduced[k].xreplace({sym: expr})
            # Every use now contains the signed expression, so we can
            # drop the temporary's definition.
            replaced.pop(i)
            if i != 0:
                i -= 1

        # Step 5.b: Consider sums and products of at most two symbols or
        # rational numbers, as well as the square of a single symbol.
        if (
            (expr.func in {sp.Add, sp.Mul})
            and 0 < len(expr.args) <= 2
            and all(
                (arg.func == sp.Symbol or arg.is_Integer or arg.is_Rational)
                for arg in expr.args
            )
        ) or (
            expr.func == sp.Pow and expr.args[0].func == sp.Symbol and expr.args[1] == 2
        ):
            # Count occurrences in the assignments. Checking free_symbols
            # alone would count two uses in one expression as a single use.
            sym_count = 0
            for k in range(len(replaced) - i):
                if sym in replaced[i + k][1].free_symbols:
                    for arg in sp.preorder_traversal(replaced[i + k][1]):
                        if arg.func == sp.Symbol and str(arg) == str(sym):
                            sym_count += 1

            # Count uses in the reduced expressions too. Once the count exceeds
            # two, further uses cannot change the decision in Step 5.c.
            for element in reduced:
                if sym_count <= 2 and sym in element.free_symbols:
                    str_sym = str(sym)
                    for arg in sp.preorder_traversal(element):
                        if arg.func == sp.Symbol and str(arg) == str_sym:
                            sym_count += 1

            # Step 5.c: Inline these expressions only when used once or twice.
            if 0 < sym_count <= 2:
                for k in range(i + 1, len(replaced)):
                    if sym in replaced[k][1].free_symbols:
                        replaced[k] = (
                            replaced[k][0],
                            replaced[k][1].xreplace({sym: expr}),
                        )
                for k, element in enumerate(reduced):
                    if sym in element.free_symbols:
                        reduced[k] = reduced[k].xreplace({sym: expr})
                # Removing this definition shifts the next one into its slot.
                # Offset the loop increment so we still examine that definition.
                replaced.pop(i)
                i -= 1
        i += 1

    # Step 6: Keep only the temporaries needed to compute the outputs.
    if replaced:
        # Step 6.a: Start with symbols that appear directly in the outputs.
        used_symbols = set()
        for expr in reduced:
            used_symbols.update(expr.free_symbols)

        final_replaced = []

        # Step 6.b: Walk backward so each retained assignment adds its own
        # dependencies before their definitions are visited.
        for sym, expr in reversed(replaced):
            if sym in used_symbols:
                final_replaced.append((sym, expr))
                used_symbols.update(expr.free_symbols)

        # Step 6.c: Restore the order in which the assignments must be evaluated.
        final_replaced = list(reversed(final_replaced))

        replaced = final_replaced

    return replaced, reduced


def sort_cse_output_deterministically(
    cse_output: Tuple[List[Tuple[sp.Symbol, sp.Expr]], List[sp.Expr]],
    symbol_prefix: str = "",
    reserved_names: AbstractSet[str] = frozenset(),
) -> Tuple[List[Tuple[sp.Symbol, sp.Expr]], List[sp.Expr]]:
    """
    Order CSE assignments by dependency and give their temporaries numbered names.

    This pass aims to make generated code reproducible after sp.cse(..., order="none").
    Among assignments whose dependencies are already defined, sort by operation
    count and then by expression structure. Ties retain the input order, so
    permuting the input can still change which temporary gets each name.

    :param cse_output: Output from SymPy CSE or `cse_postprocess()`.
    :param symbol_prefix: Prefix used when renaming temporary symbols.
    :param reserved_names: Names to preserve, such as output variable names.
        An explicit SCALAR_TMP assignment with a reserved name keeps that name.
    :return: Ordered and renamed assignments and the corresponding reduced expressions.
    :raises ValueError: If the replacement graph contains a dependency cycle.

    Doctests:
    >>> from sympy.abc import v, x, y, z
    >>> a0, a1, a2, a3 = sp.symbols("a0:4")

    A sum with one addition precedes a product with two multiplications.

    >>> terms = [(a0, x*y*z), (a1, x + y)]
    >>> sort_cse_output_deterministically((terms, [a1 - a0]))
    ([(tmp0, x + y), (tmp1, x*y*z)], [tmp0 - tmp1])

    Two sums are ready at once. Reversing the arguments of x + y, swapping
    temporary names and reordering the definitions must preserve the order
    of both sums and their dependents. Subtraction exposes swapped outputs.

    >>> sums = [(a0, sp.Add(y, x, evaluate=False)), (a1, x + z)]
    >>> uses = [(a2, a0 + v), (a3, a1 + v)]
    >>> sort_cse_output_deterministically((sums + uses, [a2 - a3]), "t_")
    ([(t_tmp0, x + y), (t_tmp1, x + z), (t_tmp2, t_tmp0 + v), (t_tmp3, t_tmp1 + v)], [t_tmp2 - t_tmp3])
    >>> swapped = [(a0, x + z), (a1, x + y)]
    >>> sort_cse_output_deterministically((uses + swapped, [a3 - a2]), "t_")
    ([(t_tmp0, x + y), (t_tmp1, x + z), (t_tmp2, t_tmp0 + v), (t_tmp3, t_tmp1 + v)], [t_tmp2 - t_tmp3])

    Skip an input symbol, a function name and a reserved output name when
    numbering temporaries. The explicit assignment to flux keeps its name.

    >>> tmp0, flux = sp.symbols("tmp0 flux")
    >>> tmp1 = sp.Function("tmp1")
    >>> assignments = [(flux, a0**2), (a0, tmp0 + tmp1(x))]
    >>> sort_cse_output_deterministically(
    ...     (assignments, [flux - a0]), reserved_names={"tmp2", "flux"}
    ... )
    ([(tmp3, tmp0 + tmp1(x)), (flux, tmp3**2)], [flux - tmp3])

    Reconstruct both original expressions by substituting assignments in
    reverse evaluation order. A use before its definition leaves a temporary
    in the result.

    >>> product = (x + y)*(x + z)
    >>> exprs = [product**2 + sp.sin(product), x + y + sp.cos(product)]
    >>> cse_output = cse_postprocess(sp.cse(exprs, order="none"))
    >>> assignments, outputs = sort_cse_output_deterministically(cse_output, "psi4_")
    >>> substitutions = list(reversed(assignments))
    >>> first, second = [e.subs(substitutions) for e in outputs]
    >>> sp.simplify(first - exprs[0]), sp.simplify(second - exprs[1])
    (0, 0)

    Neither assignment in a cycle can be evaluated first.

    >>> sort_cse_output_deterministically(([(a0, a1 + 1), (a1, a0 + 1)], [a0]))
    Traceback (most recent call last):
        ...
    ValueError: CSE replacements contain a dependency cycle.
    """
    # Step 1: Build comparison keys that do not depend on SymPy's temporary names.
    # Sorting the assignments after sp.cse(..., order="none") avoids the cost
    # of canonical ordering during CSE on large shared expressions.
    SortKey = Tuple[object, ...]

    def _stable_float_key(value: sp.Float) -> SortKey:
        """
        Construct a deterministic key for a SymPy float using public APIs only.

        :param value: SymPy float to be keyed.
        :return: Tuple key that can be used in deterministic sorting.
        """
        return ("Float", value.sort_key())

    def _stable_expr_key(
        expr: sp.Basic,
        resolved_symbol_ranks: Dict[sp.Symbol, int],
        cache: Dict[sp.Basic, SortKey],
    ) -> SortKey:
        """
        Build a deterministic structural key for expressions.

        The key is designed to remain stable even when SymPy changes the
        ordering of unsorted CSE temporaries. It does so by ignoring the
        original temporary-symbol names, normalizing argument order for
        commutative subexpressions, and avoiding version-sensitive string
        representations.

        :param expr: SymPy expression to be keyed.
        :param resolved_symbol_ranks: Map from already-ordered CSE symbols to
            their deterministic ranks.
        :param cache: Memoization cache for keys within one comparison pass.
        :return: Tuple key that can be used in deterministic sorting.
        """
        # Step 1.a: Reuse the key when a subexpression occurs more than once.
        cached = cache.get(expr)
        if cached is not None:
            return cached

        # Step 1.b: Identify resolved temporaries by rank, input symbols by name
        # and numeric constants by their SymPy type and value.
        key: SortKey
        if isinstance(expr, sp.Symbol):
            if expr in resolved_symbol_ranks:
                key = ("ResolvedSymbol", resolved_symbol_ranks[expr])
            else:
                key = ("Symbol", expr.name)
        elif isinstance(expr, sp.Integer):
            key = ("Integer", int(expr))
        elif isinstance(expr, sp.Rational):
            key = ("Rational", expr.p, expr.q)
        elif isinstance(expr, sp.Float):
            key = _stable_float_key(expr)
        elif expr.is_NumberSymbol:
            key = ("NumberSymbol", expr.sort_key())
        elif expr.is_Atom:
            key = ("Atom", expr.sort_key())
        else:
            # Step 1.c: For a commutative result, sort only the argument keys.
            # This can give x**y and y**x the same key without changing either power.
            arg_keys = tuple(
                _stable_expr_key(arg, resolved_symbol_ranks, cache) for arg in expr.args
            )
            if expr.is_commutative and len(arg_keys) > 1:
                arg_keys = tuple(sorted(arg_keys))
            key = ("Expr", expr.class_key(), len(arg_keys), arg_keys)

        cache[expr] = key
        return key

    # Step 2: Count operations and record which other temporaries each assignment needs.
    replaced, reduced = cse_output
    if not replaced:
        return replaced, reduced

    replaced_lookup = dict(replaced)
    replacement_op_counts = {
        sym: sp.count_ops(expr) for sym, expr in replaced_lookup.items()
    }
    unresolved_dependencies: Dict[sp.Symbol, Set[sp.Symbol]] = {
        sym: {
            cast(sp.Symbol, free_sym)
            for free_sym in expr.free_symbols
            if free_sym in replaced_lookup
        }
        for sym, expr in replaced
    }
    ordered_symbols: List[sp.Symbol] = []
    resolved_symbol_ranks: Dict[sp.Symbol, int] = {}
    num_resolved_symbols = 0

    # Step 3: Assign ranks in dependency order.
    while unresolved_dependencies:
        # Step 3.a: Among ready assignments, compare operation counts first, then
        # expression keys. Equal keys retain their input order.
        ready_symbols = sorted(
            (
                sym
                for sym, dependencies in unresolved_dependencies.items()
                if not dependencies
            ),
            key=lambda sym: (
                replacement_op_counts[sym],
                _stable_expr_key(replaced_lookup[sym], resolved_symbol_ranks, {}),
            ),
        )

        # Step 3.b: If no assignment is ready, the dependency graph contains a cycle.
        if not ready_symbols:
            raise ValueError("CSE replacements contain a dependency cycle.")

        # Step 3.c: Use these ranks when comparing the next group of assignments.
        for sym in ready_symbols:
            ordered_symbols.append(sym)
            resolved_symbol_ranks[sym] = num_resolved_symbols
            num_resolved_symbols += 1
            del unresolved_dependencies[sym]
        for dependencies in unresolved_dependencies.values():
            dependencies.difference_update(ready_symbols)

    # Step 4: Reserve output names, input symbols and function names before renaming.
    taken = set(reserved_names)
    for expr in [*replaced_lookup.values(), *reduced]:
        taken.update(
            cast(sp.Symbol, free_sym).name
            for free_sym in expr.free_symbols
            if free_sym not in replaced_lookup
        )
        taken.update(func.func.__name__ for func in expr.atoms(sp.Function))

    # Step 5: Number temporaries in rank order, skipping names already in use.
    symbol_map: Dict[sp.Symbol, sp.Symbol] = {}
    tmp_number = 0
    for sym in ordered_symbols:
        # A reserved name, such as a SCALAR_TMP output, keeps its name.
        if sym.name in reserved_names:
            symbol_map[sym] = sym
            continue
        while f"{symbol_prefix}tmp{tmp_number}" in taken:
            tmp_number += 1
        symbol_map[sym] = sp.Symbol(f"{symbol_prefix}tmp{tmp_number}")
        tmp_number += 1

    # Step 6: Apply the same renaming to definitions, their uses and the outputs.
    renamed_replaced = [
        (symbol_map[sym], replaced_lookup[sym].xreplace(symbol_map))
        for sym in ordered_symbols
    ]
    renamed_reduced = [expr.xreplace(symbol_map) for expr in reduced]
    return renamed_replaced, renamed_reduced


if __name__ == "__main__":
    import doctest
    import sys

    # Step 1: Run the module's symbolic examples and report any failures.
    results = doctest.testmod()

    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
