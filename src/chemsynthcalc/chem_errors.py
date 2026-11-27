"""
Module that contains custom errors for use in `ChemSynthCalc`
"""


class EmptyFormula(Exception):
    """
    The formula string is empty
    """


class NoSuchAtom(Exception):
    """
    Found atom(s) that are not in the periodic table.
    """


class InvalidCharacter(Exception):
    """
    Found some characters that do not belong in the
    chemical formula or reaction.
    """


class MoreThanOneAdduct(Exception):
    """
    There is more than one adduct (*).
    """


class BracketsNotPaired(Exception):
    """
    Some brackets do not come in pairs.
    """


class EmptyReaction(Exception):
    """
    The reaction string is empty
    """


class NoSuchMode(Exception):
    """
    Invalid calculation mode detected.
    """


class NoSuchAlgorithm(Exception):
    """
    Invalid calculation algorithm detected.
    """


class NoSeparator(Exception):
    """
    No separator was found in the reaction string.
    """


class ReactionNotBalanced(Exception):
    """
    This reaction is not balanced.
    """


class ReactantProductDifference(Exception):
    """
    The elements in reaction are not evenly
    distributed in reactants and products:
    some of atoms are only in one part of
    reaction.
    """


class BadCoeffiecients(Exception):
    """
    The coefficients are not not compliant
    (they have no physical meaning).
    """


class BalancingError(Exception):
    """
    Can't balance reaction by this method
    """
