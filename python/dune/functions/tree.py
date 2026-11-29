# SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file AUTHORS.md
# SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception OR LGPL-3.0-or-later

import warnings

duneFunctionsLayouts = {"lexicographic": "Lexicographic", "interleaved": "Interleaved"}

def indexMergingStrategy(blocked, layout):
    return "Dune::Functions::BasisFactory::" + ("Blocked" if blocked else "Flat") + duneFunctionsLayouts[layout]


class Tree(object):
    def __init__(self, name, children=None):
        self.name = name
        self.children = []
        if children is not None:
            assert(all(isinstance(c, Tree) for c in children))
            self.children = list(children)

    def __mul__(self, other):
        return Composite(self, other)

    def __pow__(self, p):
        return Power(self, p)

    def _preBasisTypeName(self, gridViewTypeName):
        """Return the C++ type name of the pre-basis corresponding to this tree node.

        This is only used internally by ``defaultGlobalBasis``; the base class
        has no pre-basis and raises an exception.
        """
        raise Exception("Unknown type of tree: " + repr(self))


class Lagrange(Tree):
    def __init__(self, order):
        Tree.__init__(self, "Lagrange")
        self.order = order

    def __repr__(self):
        return "Lagrange<" + str(self.order) + ">"

    def _preBasisTypeName(self, gridViewTypeName):
        """Return the C++ type name of the Lagrange pre-basis of this order on the given grid view."""
        return "Dune::Functions::LagrangePreBasis< " + gridViewTypeName + " , " + str(self.order) + " >"


class DG(Tree):
    def __init__(self, order, dimRange=1):
        Tree.__init__(self, "DG")
        self.order = order
        self.dimRange = dimRange

    def __repr__(self):
        if self.dimRange == 1:
            return "DG<" + str(self.order) + ">"
        else:
            return "DG<" + str(self.order) + ">^" + str(self.dimRange)

    def _preBasisTypeName(self, gridViewTypeName):
        """DG spaces are not supported by dune-functions, so this always raises an exception."""
        raise Exception(repr(self) + " not supported by dune-functions.")


class Nedelec(Tree):
    def __init__(self, kind, order):
        Tree.__init__(self, "Nedelec")
        self.kind = kind
        self.order = order

    def __repr__(self):
        return "Nedelec<" + str(self.kind) + "," + str(self.order) + ">"

    def _preBasisTypeName(self, gridViewTypeName):
        """Return the C++ type name of the Nedelec pre-basis of this kind and order on the given grid view."""
        return "Dune::Functions::NedelecPreBasis< " + gridViewTypeName + ", double, " + str(self.kind) + ", " + str(self.order) + " >"


class RaviartThomas(Tree):
    def __init__(self, order):
        Tree.__init__(self, "RaviartThomas")
        self.order = order

    def __repr__(self):
        return "RaviartThomas<" + str(self.order) + ">"

    def _preBasisTypeName(self, gridViewTypeName):
        """Return the C++ type name of the Raviart-Thomas pre-basis of this order on the given grid view."""
        return "Dune::Functions::RaviartThomasPreBasis< " + gridViewTypeName + ", " + str(self.order) + " >"


class Composite(Tree):
    def __init__(self, *args, **kwargs):
        assert len(args) > 0
        Tree.__init__(self, "Composite", args)
        # Please do not change the defaults here without taking the C++ interface into account
        self.blocked = kwargs.get("blocked", False)
        self.layout = kwargs.get("layout", "lexicographic")

    def __repr__(self):
        return "(" + " * ".join(repr(c) for c in self.children) + ")"

    def _preBasisTypeName(self, gridViewTypeName):
        """Return the C++ type name of the composite pre-basis combining all children on the given grid view."""
        IMS = indexMergingStrategy(self.blocked, self.layout)
        ChildPreBases = " , ".join(c._preBasisTypeName(gridViewTypeName) for c in self.children)
        return "Dune::Functions::CompositePreBasis< " + IMS + " , " + ChildPreBases + " >"


class Power(Tree):
    def __init__(self, children, exponent, **kwargs):
        assert children is not None
        Tree.__init__(self, "Power", [children])
        assert len(self.children) == 1
        self.exponent = exponent
        # Please do not change the defaults here without taking the C++ interface into account
        self.blocked = kwargs.get("blocked", False)
        self.layout = kwargs.get("layout", "interleaved")

    def __repr__(self):
        if self.exponent == 1:
            return repr(self.children[0])
        else:
            return "[" + repr(self.children[0]) + "]^" + str(self.exponent)

    def _preBasisTypeName(self, gridViewTypeName):
        """Return the C++ type name of the power pre-basis of this exponent over the child on the given grid view."""
        IMS = indexMergingStrategy(self.blocked, self.layout)
        ChildPreBasis = self.children[0]._preBasisTypeName(gridViewTypeName)
        return "Dune::Functions::PowerPreBasis< " + IMS + " , " + ChildPreBasis + " , " + str(self.exponent) + " >"
