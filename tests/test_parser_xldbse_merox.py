#!/usr/bin/env python3

# pyXLMS - TESTS
# 2025 (c) Micha Johannes Birklbauer
# https://github.com/michabirklbauer/
# micha.birklbauer@gmail.com

import pytest

MEROX1 = "data/merox/XLpeplib_Beveridge_QEx-HFX_DSS_R1.csv"
MEROX2 = "data/merox/XLpeplib_Beveridge_QEx-HFX_DSS_R1.zhrm"
MEROX3 = "data/merox/cas11.csv"
# excerpts of public PRIDE deposits PXD008348 and PXD015080 (rows copied verbatim)
MEROX4 = "data/merox/PXD008348_Npl3HMT1_DSSO_R1_excerpt.zhrm"
MEROX5 = "data/merox/PXD015080_N29_excerpt.zhrm"


def test1():
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import modifications_to_str as mts

    pr = read_merox(MEROX1, crosslinker="DSS")
    assert pr["data_type"] == "parser_result"
    assert pr["completeness"] == "partial"
    assert pr["search_engine"] == "MeroX"
    assert pr["crosslink-spectrum-matches"] is not None
    assert pr["crosslinks"] is None

    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 93

    csm = csms[0]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "GKSDNVPSEEVVK"
    assert mts(csm["alpha_modifications"]) == "(2:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 2
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [870]
    assert csm["alpha_proteins_peptide_positions"] == [869]
    assert csm["alpha_score"] == pytest.approx(13.14747)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "VKYVTEGMR"
    assert (
        mts(csm["beta_modifications"])
        == "(2:[DSS|138.06808]);(8:[Oxidation|15.994915])"
    )
    assert csm["beta_peptide_crosslink_position"] == 2
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [532]
    assert csm["beta_proteins_peptide_positions"] == [531]
    assert csm["beta_score"] == pytest.approx(12.143336)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(97.0)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 10061
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(3099.0)
    assert csm["ion_mobility"] is None

    csm = csms[-1]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "KLVDSTDK"
    assert mts(csm["alpha_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 1
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [145]
    assert csm["alpha_proteins_peptide_positions"] == [145]
    assert csm["alpha_score"] == pytest.approx(77.979659)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "KLVDSTDK"
    assert mts(csm["beta_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["beta_peptide_crosslink_position"] == 1
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [145]
    assert csm["beta_proteins_peptide_positions"] == [145]
    assert csm["beta_score"] == pytest.approx(77.979659)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(139)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 8258
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(2605.0)
    assert csm["ion_mobility"] is None


def test2():
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import modifications_to_str as mts

    pr = read_merox(MEROX2, crosslinker="DSS")
    assert pr["data_type"] == "parser_result"
    assert pr["completeness"] == "partial"
    assert pr["search_engine"] == "MeroX"
    assert pr["crosslink-spectrum-matches"] is not None
    assert pr["crosslinks"] is None

    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 93

    csm = csms[0]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "GKSDNVPSEEVVK"
    assert mts(csm["alpha_modifications"]) == "(2:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 2
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [870]
    assert csm["alpha_proteins_peptide_positions"] == [869]
    assert csm["alpha_score"] == pytest.approx(13.14747)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "VKYVTEGMR"
    assert (
        mts(csm["beta_modifications"])
        == "(2:[DSS|138.06808]);(8:[Oxidation|15.994915])"
    )
    assert csm["beta_peptide_crosslink_position"] == 2
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [532]
    assert csm["beta_proteins_peptide_positions"] == [531]
    assert csm["beta_score"] == pytest.approx(12.143336)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(97.0)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 10061
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(3099.0)
    assert csm["ion_mobility"] is None

    csm = csms[-1]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "KLVDSTDK"
    assert mts(csm["alpha_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 1
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [145]
    assert csm["alpha_proteins_peptide_positions"] == [145]
    assert csm["alpha_score"] == pytest.approx(77.979659)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "KLVDSTDK"
    assert mts(csm["beta_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["beta_peptide_crosslink_position"] == 1
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [145]
    assert csm["beta_proteins_peptide_positions"] == [145]
    assert csm["beta_score"] == pytest.approx(77.979659)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(139)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 8258
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(2605.0)
    assert csm["ion_mobility"] is None


def test3():
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import modifications_to_str as mts

    pr = read_merox(MEROX3, crosslinker="DSS")
    assert pr["data_type"] == "parser_result"
    assert pr["completeness"] == "partial"
    assert pr["search_engine"] == "MeroX"
    assert pr["crosslink-spectrum-matches"] is not None
    assert pr["crosslinks"] is None

    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 93

    csm = csms[0]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "GKSDNVPSEEVVK"
    assert mts(csm["alpha_modifications"]) == "(2:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 2
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [870]
    assert csm["alpha_proteins_peptide_positions"] == [869]
    assert csm["alpha_score"] == pytest.approx(13.14747)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "VKYVTEGMR"
    assert (
        mts(csm["beta_modifications"])
        == "(2:[DSS|138.06808]);(8:[Oxidation|15.994915])"
    )
    assert csm["beta_peptide_crosslink_position"] == 2
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [532]
    assert csm["beta_proteins_peptide_positions"] == [531]
    assert csm["beta_score"] == pytest.approx(12.143336)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(97.0)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 10061
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(3099.0)
    assert csm["ion_mobility"] is None

    csm = csms[-1]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "KLVDSTDK"
    assert mts(csm["alpha_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 1
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [145]
    assert csm["alpha_proteins_peptide_positions"] == [145]
    assert csm["alpha_score"] == pytest.approx(77.979659)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "KLVDSTDK"
    assert mts(csm["beta_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["beta_peptide_crosslink_position"] == 1
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [145]
    assert csm["beta_proteins_peptide_positions"] == [145]
    assert csm["beta_score"] == pytest.approx(77.979659)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(139)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 8258
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(2605.0)
    assert csm["ion_mobility"] is None


def test4():
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import modifications_to_str as mts

    with open(MEROX1, "r", encoding="utf-8") as f:
        pr = read_merox(f, crosslinker="DSS")
        f.close()

    assert pr["data_type"] == "parser_result"
    assert pr["completeness"] == "partial"
    assert pr["search_engine"] == "MeroX"
    assert pr["crosslink-spectrum-matches"] is not None
    assert pr["crosslinks"] is None

    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 93

    csm = csms[0]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "GKSDNVPSEEVVK"
    assert mts(csm["alpha_modifications"]) == "(2:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 2
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [870]
    assert csm["alpha_proteins_peptide_positions"] == [869]
    assert csm["alpha_score"] == pytest.approx(13.14747)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "VKYVTEGMR"
    assert (
        mts(csm["beta_modifications"])
        == "(2:[DSS|138.06808]);(8:[Oxidation|15.994915])"
    )
    assert csm["beta_peptide_crosslink_position"] == 2
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [532]
    assert csm["beta_proteins_peptide_positions"] == [531]
    assert csm["beta_score"] == pytest.approx(12.143336)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(97.0)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 10061
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(3099.0)
    assert csm["ion_mobility"] is None

    csm = csms[-1]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "KLVDSTDK"
    assert mts(csm["alpha_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 1
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [145]
    assert csm["alpha_proteins_peptide_positions"] == [145]
    assert csm["alpha_score"] == pytest.approx(77.979659)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "KLVDSTDK"
    assert mts(csm["beta_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["beta_peptide_crosslink_position"] == 1
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [145]
    assert csm["beta_proteins_peptide_positions"] == [145]
    assert csm["beta_score"] == pytest.approx(77.979659)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(139)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 8258
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(2605.0)
    assert csm["ion_mobility"] is None


def test5():
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import modifications_to_str as mts

    with open(MEROX2, "rb") as f:
        pr = read_merox(f, crosslinker="DSS")
        f.close()

    assert pr["data_type"] == "parser_result"
    assert pr["completeness"] == "partial"
    assert pr["search_engine"] == "MeroX"
    assert pr["crosslink-spectrum-matches"] is not None
    assert pr["crosslinks"] is None

    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 93

    csm = csms[0]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "GKSDNVPSEEVVK"
    assert mts(csm["alpha_modifications"]) == "(2:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 2
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [870]
    assert csm["alpha_proteins_peptide_positions"] == [869]
    assert csm["alpha_score"] == pytest.approx(13.14747)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "VKYVTEGMR"
    assert (
        mts(csm["beta_modifications"])
        == "(2:[DSS|138.06808]);(8:[Oxidation|15.994915])"
    )
    assert csm["beta_peptide_crosslink_position"] == 2
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [532]
    assert csm["beta_proteins_peptide_positions"] == [531]
    assert csm["beta_score"] == pytest.approx(12.143336)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(97.0)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 10061
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(3099.0)
    assert csm["ion_mobility"] is None

    csm = csms[-1]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "KLVDSTDK"
    assert mts(csm["alpha_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 1
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [145]
    assert csm["alpha_proteins_peptide_positions"] == [145]
    assert csm["alpha_score"] == pytest.approx(77.979659)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "KLVDSTDK"
    assert mts(csm["beta_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["beta_peptide_crosslink_position"] == 1
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [145]
    assert csm["beta_proteins_peptide_positions"] == [145]
    assert csm["beta_score"] == pytest.approx(77.979659)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(139)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 8258
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(2605.0)
    assert csm["ion_mobility"] is None


def test6():
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import modifications_to_str as mts

    with open(MEROX3, "r", encoding="utf-8") as f:
        pr = read_merox(f, crosslinker="DSS")
        f.close()

    assert pr["data_type"] == "parser_result"
    assert pr["completeness"] == "partial"
    assert pr["search_engine"] == "MeroX"
    assert pr["crosslink-spectrum-matches"] is not None
    assert pr["crosslinks"] is None

    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 93

    csm = csms[0]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "GKSDNVPSEEVVK"
    assert mts(csm["alpha_modifications"]) == "(2:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 2
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [870]
    assert csm["alpha_proteins_peptide_positions"] == [869]
    assert csm["alpha_score"] == pytest.approx(13.14747)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "VKYVTEGMR"
    assert (
        mts(csm["beta_modifications"])
        == "(2:[DSS|138.06808]);(8:[Oxidation|15.994915])"
    )
    assert csm["beta_peptide_crosslink_position"] == 2
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [532]
    assert csm["beta_proteins_peptide_positions"] == [531]
    assert csm["beta_score"] == pytest.approx(12.143336)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(97.0)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 10061
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(3099.0)
    assert csm["ion_mobility"] is None

    csm = csms[-1]
    assert csm["data_type"] == "crosslink-spectrum-match"
    assert csm["completeness"] == "partial"
    assert csm["alpha_peptide"] == "KLVDSTDK"
    assert mts(csm["alpha_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["alpha_peptide_crosslink_position"] == 1
    assert csm["alpha_proteins"] == ["Cas9"]
    assert csm["alpha_proteins_crosslink_positions"] == [145]
    assert csm["alpha_proteins_peptide_positions"] == [145]
    assert csm["alpha_score"] == pytest.approx(77.979659)
    assert not csm["alpha_decoy"]
    assert csm["beta_peptide"] == "KLVDSTDK"
    assert mts(csm["beta_modifications"]) == "(1:[DSS|138.06808])"
    assert csm["beta_peptide_crosslink_position"] == 1
    assert csm["beta_proteins"] == ["Cas9"]
    assert csm["beta_proteins_crosslink_positions"] == [145]
    assert csm["beta_proteins_peptide_positions"] == [145]
    assert csm["beta_score"] == pytest.approx(77.979659)
    assert not csm["beta_decoy"]
    assert csm["crosslink_type"] == "intra"
    assert csm["score"] == pytest.approx(139)
    assert csm["spectrum_file"] == "XLpeplib_Beveridge_QEx-HFX_DSS_R1"
    assert csm["scan_nr"] == 8258
    assert csm["charge"] == 4
    assert csm["retention_time"] == pytest.approx(2605.0)
    assert csm["ion_mobility"] is None


def test7():
    from pyXLMS.parser import read_merox

    err_str = (
        r"Cannot infer crosslinker mass because crosslinker is unknown\. "
        r"Please specify crosslinker mass manually!"
    )
    with pytest.raises(KeyError, match=err_str):
        _ = read_merox(MEROX1, crosslinker="DiSPASO")


def test8():
    # scan number without spectrum file, e.g. "8464"
    from pyXLMS.parser import read_merox

    pr = read_merox(MEROX4, crosslinker="DSSO")
    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 3
    assert [csm["spectrum_file"] for csm in csms] == ["", "", ""]
    assert [csm["scan_nr"] for csm in csms] == [8464, 9519, 10115]
    assert [csm["retention_time"] for csm in csms] == pytest.approx(
        [1875.0, 2081.0, 2192.0]
    )
    assert csms[0]["alpha_peptide"] == "DSATEKTK"
    assert csms[0]["beta_peptide"] == "LTAKR"


def test9():
    # spectrum title with raw file and native id, with and without leading "(-1)"
    from pyXLMS.parser import read_merox

    pr = read_merox(MEROX5, crosslinker="HSAKp", parse_modifications=False)
    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 4
    assert [csm["spectrum_file"] for csm in csms] == [
        "20190726_stamch_BSA_HSAKp_MODDE_N29"
    ] * 4
    assert [csm["scan_nr"] for csm in csms] == [10031, 10529, 10498, 10539]
    assert [csm["charge"] for csm in csms] == [4, 5, 4, 4]


@pytest.mark.parametrize(
    "scan_nr_and_file,scan_nr,spectrum_file",
    [
        (
            "10061~XLpeplib_Beveridge_QEx-HFX_DSS_R1",
            10061,
            "XLpeplib_Beveridge_QEx-HFX_DSS_R1",
        ),
        ("7755", 7755, ""),
        ("9512-9606", 9512, ""),
        (
            "10005-10006~f3-1828-MS2MS2-rhogrk-mc4-01",
            10005,
            "f3-1828-MS2MS2-rhogrk-mc4-01",
        ),
        (
            "(-1) 10263-10264~f3-1828-MS2MS2-rhogrk-mc4-01",
            10263,
            "f3-1828-MS2MS2-rhogrk-mc4-01",
        ),
        (
            '(-1) 20190726_stamch_BSA_HSAKp_MODDE_N29.10031.10031.4 File:"20190726_stamch_BSA_HSAKp_MODDE_N29.raw", '
            'NativeID:"controllerType=0 controllerNumber=1 scan=10031"',
            10031,
            "20190726_stamch_BSA_HSAKp_MODDE_N29",
        ),
        (
            'X-link_trypsin_Craig.3721.3721.2 File:"X-link_trypsin_Craig.raw", '
            'NativeID:"controllerType=0 controllerNumber=1 scan=3721"',
            3721,
            "X-link_trypsin_Craig",
        ),
        (
            "NS=2247,2252,2254-2257~APX-BA5_100DSBU_S1-C1_1_4266.d_unsorted",
            2247,
            "APX-BA5_100DSBU_S1-C1_1_4266.d_unsorted",
        ),
        (
            "NS=sn10318~6b705f9e9cdedd27___Xpl1_001268.raw.-1",
            10318,
            "6b705f9e9cdedd27___Xpl1_001268.raw.-1",
        ),
        (
            'Locus:1.1.1.2950.17 File:"TB05_M1.wiff"',
            None,
            'Locus:1.1.1.2950.17 File:"TB05_M1.wiff"',
        ),
        # spectrum title with annotations (PRIDE deposit PXD031339)
        (
            'QE35501LM.1633.1633.4 MSn:"707.854395877474" RTmin:"16.776091999999998" '
            'File:"QE35501LM.raw", NativeID:"controllerType=0 controllerNumber=1 scan=1633"',
            1633,
            "QE35501LM",
        ),
        # the same scan number written with leading zeros
        (
            'run.001633.001633.4 File:"run.raw", NativeID:"controllerType=0 scan=1633"',
            1633,
            "run",
        ),
        # StavroX (PRIDE deposit PXD028039)
        ("3324_AJ_Dimer-Tryp|3953", 3953, "3324_AJ_Dimer-Tryp"),
        # Bruker timsTOF (PRIDE deposit PXD027234), no scan number
        (
            "(-1) 11238 +MS2(650.0308), 32.6eV, 52.2min, 1/K0=0.850 #17538-17540|"
            "count(pasefframemsmsinfo.precursor)=3|delta=25|Id=11238|AverageMz=650.4381726071|"
            "MonoisotopicMz=650.030798142347|Charge=3|Intensity=7751|"
            "ScanNumber=1161.06182295069~BSA_DSAU125_1",
            None,
            "11238 +MS2(650.0308), 32.6eV, 52.2min, 1/K0=0.850 #17538-17540|"
            "count(pasefframemsmsinfo.precursor)=3|delta=25|Id=11238|AverageMz=650.4381726071|"
            "MonoisotopicMz=650.030798142347|Charge=3|Intensity=7751|"
            "ScanNumber=1161.06182295069~BSA_DSAU125_1",
        ),
        (
            "10067, 10078 +MS2(647.7008), 35.6eV, 53.6min, 1/K0=0.858 #17593-17607|"
            "Id=10067|Charge=3~Ribosome_DSBU_1",
            None,
            "10067, 10078 +MS2(647.7008), 35.6eV, 53.6min, 1/K0=0.858 #17593-17607|"
            "Id=10067|Charge=3~Ribosome_DSBU_1",
        ),
        # no spectrum title (PRIDE deposit PXD021872)
        ("N/A", None, ""),
        # Bruker timsTOF spectrum titles with native IDs (PRIDE deposits PXD067659,
        # PXD064795): the title's number and the native ID's differ, no scan number
        (
            "(-1) 20250527_p-Tau_ARA_DSBU_t0_12_GC1_1_5671.10158.10158.3 "
            'File:"20250527_p-Tau_ARA_DSBU_t0_12_GC1_1_5671.d", '
            'NativeID:"merged=54255 frame=15456 scanStart=1011 scanEnd=1035"'
            "~20250527_p-Tau_ARA_DSBU_t0_12_GC1_1_5671",
            None,
            "20250527_p-Tau_ARA_DSBU_t0_12_GC1_1_5671.10158.10158.3 "
            'File:"20250527_p-Tau_ARA_DSBU_t0_12_GC1_1_5671.d", '
            'NativeID:"merged=54255 frame=15456 scanStart=1011 scanEnd=1035"'
            "~20250527_p-Tau_ARA_DSBU_t0_12_GC1_1_5671",
        ),
        (
            'File:"20250314_0313prep_BSA1_59ev95ev_BD1_1_480.d",NativeID:"scan=10246,Cmpd 9911, '
            '+PASEF(904.4957), 52.9eV, 42.9+-0.4min, 1/K0=1.107, #6994-7104"',
            None,
            'File:"20250314_0313prep_BSA1_59ev95ev_BD1_1_480.d",NativeID:"scan=10246,Cmpd 9911, '
            '+PASEF(904.4957), 52.9eV, 42.9+-0.4min, 1/K0=1.107, #6994-7104"',
        ),
        # DTA file names (PRIDE deposit PXD043563)
        (
            "20220316_EXPL0_LC12_IAH_collab_SH_XL_SHA-GluC_01.10058.10058.6.4.dta",
            10058,
            "20220316_EXPL0_LC12_IAH_collab_SH_XL_SHA-GluC_01",
        ),
        ("run.2210.2212.3.dta", 2210, "run"),
        ("run.1.2210.2212.3.dta", 2210, "run.1"),
        # a scan number written as a decimal number (PRIDE deposit PXD039606)
        ("48443.0", 48443, ""),
        ("48443.0~run", 48443, "run"),
        # values no scan number can be read from: the whole value identifies the spectrum
        ('scan File:"run.raw"', None, 'scan File:"run.raw"'),
        ("(-1) spectrum 12~run", None, "spectrum 12~run"),
        ("48443.5", None, "48443.5"),
        ('(-1) scan File:"run.raw"', None, 'scan File:"run.raw"'),
        # a Thermo spectrum title followed by "~run"
        (
            'run.1633.1633.4 File:"run.raw", NativeID:"controllerType=0 scan=1633"~run',
            1633,
            "run",
        ),
        # a timsTOF spectrum title without "~run": its number is still not a scan number
        (
            'run.10158.10158.3 File:"run.d", NativeID:"merged=54255 frame=15456"',
            None,
            'run.10158.10158.3 File:"run.d", NativeID:"merged=54255 frame=15456"',
        ),
        # a PASEF native ID after a spectrum title: no scan number
        (
            'run.11.11.3 File:"run.d", NativeID:"scan=11,Cmpd 9911, +PASEF(904.4957)"',
            None,
            'run.11.11.3 File:"run.d", NativeID:"scan=11,Cmpd 9911, +PASEF(904.4957)"',
        ),
        # a Bruker title whose native ID gives the same scan number: read as before
        ('run.10158.10158.3 File:"run.d", NativeID:"scan=10158"', 10158, "run"),
        # a "~" within the quoted file name
        (
            'run.10.10.3 File:"C:\\RAW~1\\run.raw", NativeID:"controllerType=0 scan=10"~run',
            10,
            "run",
        ),
        # DTA name whose numbers give a first scan after the last in both readings
        ("run.9.3.2.1.dta", None, "run.9.3.2.1.dta"),
        ("7755.0-7760.0", 7755, ""),
        ("0.0", 0, ""),
        ("+5", 5, ""),
    ],
)
def test10(scan_nr_and_file, scan_nr, spectrum_file):
    from pyXLMS.parser._parser_xldbse_merox import __get_merox_scan_number
    from pyXLMS.parser._parser_xldbse_merox import __get_merox_spectrum_file

    assert __get_merox_scan_number(scan_nr_and_file) == scan_nr
    assert __get_merox_spectrum_file(scan_nr_and_file) == spectrum_file


def test_merox_sciex_spectrum_titles():
    # SCIEX spectrum titles (PRIDE deposit PXD024519) contain no scan number, the whole
    # title identifies the spectrum
    import io
    from pyXLMS.parser import read_merox
    from pyXLMS.transform import unique

    titles = [
        'Locus:1.1.1.2950.17 File:"TB05_M1.wiff"',
        'Locus:1.1.1.2950.17 File:"TB05_M1.wiff"',
        'Locus:1.1.1.2951.18 File:"TB05_M1.wiff"',
    ]
    with open(MEROX1, "r", encoding="utf-8") as f:
        lines = f.read().splitlines()
    rows = [lines[0]]
    for line, title in zip(lines[1:4], titles):
        cells = line.split(";")
        cells[14] = title
        rows.append(";".join(cells))
    pr = read_merox(io.BytesIO("\n".join(rows).encode("utf-8")), crosslinker="DSS")
    csms = pr["crosslink-spectrum-matches"]
    assert len(csms) == 3
    assert [csm["spectrum_file"] for csm in csms] == titles
    assert [csm["scan_nr"] for csm in csms] == [None, None, None]
    assert [csm["completeness"] for csm in csms] == ["partial"] * 3
    best = unique(csms)
    assert len(best) == 2
    assert [csm["spectrum_file"] for csm in best] == [titles[0], titles[2]]
    assert best[0]["score"] == pytest.approx(151)


@pytest.mark.parametrize(
    "value",
    [
        'run.1633.1633.4 File:"run.raw", NativeID:"controllerType=0 scan=1634"',
        'run.1633.1633.4 File:"run.raw", NativeID:"controllerType=0 scan=1634"~run',
        'run.10.10.3 File:"C:\\RAW~1\\run.raw", NativeID:"controllerType=0 scan=11"',
    ],
)
def test_merox_scan_number_of_title_and_native_id_differ(value):
    from pyXLMS.parser._parser_xldbse_merox import __get_merox_scan_number
    from pyXLMS.parser._parser_xldbse_merox import __get_merox_spectrum_file

    with pytest.raises(RuntimeError, match="Could not scan number from"):
        _ = __get_merox_scan_number(value)
    with pytest.raises(RuntimeError, match="Could not spectrum file name from"):
        _ = __get_merox_spectrum_file(value)


def test_merox_timstof_dta_and_decimal_scan_numbers():
    # Bruker timsTOF titles (PRIDE deposits PXD067659, PXD064795), a DTA name (PXD043563)
    # and a scan number read as a decimal number (PXD039606) in one table
    import io
    from pyXLMS.parser import read_merox

    titles = [
        '(-1) run.10158.10158.3 File:"run.d", NativeID:"merged=54255 frame=15456"~run',
        'File:"run.d",NativeID:"scan=10246,Cmpd 9911, +PASEF(904.4957), 52.9eV"',
        "run.10058.10058.6.4.dta",
        "48443.0",
    ]
    with open(MEROX1, "r", encoding="utf-8") as f:
        lines = f.read().splitlines()
    rows = [lines[0]]
    for line, title in zip(lines[1:5], titles):
        cells = line.split(";")
        cells[14] = title
        rows.append(";".join(cells))
    pr = read_merox(io.BytesIO("\n".join(rows).encode("utf-8")), crosslinker="DSS")
    csms = pr["crosslink-spectrum-matches"]
    assert [(csm["scan_nr"], csm["spectrum_file"]) for csm in csms] == [
        (None, titles[0][5:]),
        (None, titles[1]),
        (10058, "run"),
        (48443, ""),
    ]
