import pytest

from chemsynthcalc.chemical_reaction import ChemicalReaction

reaction: str = "KI+H2SO4=I2+H2S+K2SO4+H2O"


def test_wrong_precision() -> None:
    with pytest.raises(ValueError):
        ChemicalReaction(reaction, precision=-2)


def test_wrong_target_mass() -> None:
    with pytest.raises(ValueError):
        ChemicalReaction(reaction, target_mass=0)


def test_repr() -> None:
    assert (
        ChemicalReaction(reaction).__repr__()
        == "ChemicalReaction(KI+H2SO4=I2+H2S+K2SO4+H2O, balance, 0, 1.0, 8, True)"
    )


def test_str() -> None:
    assert ChemicalReaction(reaction).__str__() == "KI+H2SO4=I2+H2S+K2SO4+H2O"


def test_calculated_target() -> None:
    assert ChemicalReaction(reaction, target=-1)._calculated_target == 1


def test_wrong_target_high() -> None:
    with pytest.raises(IndexError):
        _ = ChemicalReaction(reaction, target=4)._calculated_target


def test_wrong_target_low() -> None:
    with pytest.raises(IndexError):
        _ = ChemicalReaction(reaction, target=-3)._calculated_target


def test_molar_masses() -> None:
    assert ChemicalReaction(reaction).molar_masses == [
        166.00247,
        98.072,
        253.80894,
        34.076,
        174.252,
        18.015,
    ]


def test_coefficients() -> None:
    assert ChemicalReaction(reaction).coefficients == [8, 5, 4, 1, 4, 4]


def test_normalized_coefficients() -> None:
    assert ChemicalReaction(reaction).normalized_coefficients == [
        2,
        1.25,
        1,
        0.25,
        1,
        1,
    ]


def test_is_balanced() -> None:
    _ = ChemicalReaction(reaction).normalized_coefficients
    assert ChemicalReaction(reaction).is_balanced == True


def test_final_reaction() -> None:
    assert ChemicalReaction(reaction).final_reaction == "8KI+5H2SO4=4I2+H2S+4K2SO4+4H2O"


def test_final_reaction_normalized() -> None:
    assert (
        ChemicalReaction(reaction).final_reaction_normalized
        == "2KI+1.25H2SO4=I2+0.25H2S+K2SO4+H2O"
    )


def test_masses() -> None:
    assert ChemicalReaction(reaction).masses == [
        1.30809001,
        0.48300111,
        1.0,
        0.03356462,
        0.68654792,
        0.07097859,
    ]


def test_coefficients_setter_invalidates_dependent_caches() -> None:
    chemical_reaction = ChemicalReaction(reaction)

    assert chemical_reaction.normalized_coefficients == [2, 1.25, 1, 0.25, 1, 1]
    assert chemical_reaction.final_reaction == "8KI+5H2SO4=4I2+H2S+4K2SO4+4H2O"
    assert (
        chemical_reaction.final_reaction_normalized
        == "2KI+1.25H2SO4=I2+0.25H2S+K2SO4+H2O"
    )
    initial_masses = chemical_reaction.masses
    initial_output = chemical_reaction.output_results

    chemical_reaction.coefficients = [1, 1, 1, 1, 1, 1]

    assert chemical_reaction.coefficients == [1, 1, 1, 1, 1, 1]
    assert chemical_reaction.normalized_coefficients == [1, 1, 1, 1, 1, 1]
    assert chemical_reaction.final_reaction == "KI+H2SO4=I2+H2S+K2SO4+H2O"
    assert chemical_reaction.final_reaction_normalized == "KI+H2SO4=I2+H2S+K2SO4+H2O"
    assert chemical_reaction.masses != initial_masses
    assert chemical_reaction.output_results is not initial_output
    assert chemical_reaction.output_results["coefficients"] == [1, 1, 1, 1, 1, 1]
    assert chemical_reaction.output_results["algorithm"] == "user"
