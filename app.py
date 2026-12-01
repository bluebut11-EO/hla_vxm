"""
app.py — Streamlit web UI for the HLA virtual crossmatch engine.

Run locally:
    pip install streamlit
    streamlit run app.py

Deploy (free): push app.py + hla_vxm.py + requirements.txt to a GitHub repo,
then at share.streamlit.io choose "Create app" and point it at app.py.

This file only builds the screen. All the real logic lives in hla_vxm.py and
is imported below — that separation (engine vs. UI) is exactly what reviewers
like to see. Synthetic data only; no PHI.
"""

import streamlit as st

from hla_vxm import (
    Donor,
    Recipient,
    virtual_crossmatch,
    eplet_mismatch,
    unacceptable_antigens,
    load_antibodies_from_csv,
    DEFAULT_MFI_CUTOFF,
)

st.set_page_config(page_title="HLA Virtual Crossmatch", page_icon="🧬", layout="centered")

# --- author header --------------------------------------------------------
AUTHOR_NAME = "EunSang"
st.markdown(f"### {AUTHOR_NAME}")
st.markdown("HLA informatics portfolio")
st.divider()

st.title("HLA Virtual Crossmatch")
st.caption("Molecular HLA typing -> serologic equivalents -> predicted crossmatch. "
           "Synthetic data only; no PHI.")

# --- settings -------------------------------------------------------------
with st.sidebar:
    st.header("Settings")
    mfi_cutoff = st.slider(
        "MFI cutoff for unacceptable antigens",
        min_value=500, max_value=15000, value=DEFAULT_MFI_CUTOFF, step=500,
        help="Antibody specificities at or above this MFI define the recipient's "
             "unacceptable antigens.",
    )

# --- inputs ---------------------------------------------------------------
left, right = st.columns(2)

with left:
    st.subheader("Donor typing")
    donor_text = st.text_area(
        "Alleles (one per line)",
        value="A*02:01\nA*24:02\nB*07:02\nB*08:01\nDRB1*03:01\nDQB1*02:01",
        height=190,
    )

with right:
    st.subheader("Recipient antibodies")
    antibody_text = st.text_area(
        "specificity,mfi (one per line)",
        value="B7,11200\nB5,9300\nDR7,6100\nA24,4200\nDQ2,3800\nB8,1500",
        height=190,
    )

st.subheader("Recipient HLA typing (for eplet mismatch)")
recipient_typing_text = st.text_area(
    "Recipient's own alleles (one per line) — leave empty to skip eplet analysis",
    value="A*01:01\nA*23:01\nB*44:02\nB*35:01\nDRB1*01:01\nDRB1*15:01\nDQB1*06:02",
    height=170,
)

# --- run ------------------------------------------------------------------
if st.button("Run virtual crossmatch", type="primary"):
    alleles = [line.strip() for line in donor_text.splitlines() if line.strip()]
    if not alleles:
        st.error("Enter at least one donor allele (e.g. A*02:01).")
        st.stop()
    donor = Donor("donor-input", alleles)

    # Reuse the CSV parser from hla_vxm by adding the header row it expects.
    csv_text = "specificity,mfi\n" + antibody_text.strip()
    try:
        antibodies = load_antibodies_from_csv(csv_text)
    except Exception as exc:  # noqa: BLE001 - surface any parse error to the user
        st.error(f"Check the antibody format (e.g. B7,11200). Error: {exc}")
        st.stop()

    recipient_alleles = [line.strip() for line in recipient_typing_text.splitlines()
                         if line.strip()]
    recipient = Recipient("recipient-input", antibodies, recipient_alleles)
    result = virtual_crossmatch(donor, recipient, mfi_cutoff)

    # Any DSA makes it POSITIVE regardless of unmapped alleles. With no DSA,
    # unmapped alleles mean we could not check part of the donor type, so the
    # honest call is INDETERMINATE, never a green "compatible".
    if result.result == "POSITIVE":
        st.error(f"## {result.result} — predicted incompatible")
    elif result.unmapped_alleles:
        st.warning("## INDETERMINATE — some donor alleles could not be converted "
                   "to serologic antigens, so compatibility cannot be predicted")
    else:
        st.success(f"## {result.result} — predicted compatible")

    st.markdown("**Donor serologic type:** " + ", ".join(result.donor_antigens))

    ua = unacceptable_antigens(recipient, mfi_cutoff)
    st.markdown(f"**Unacceptable antigens (MFI >= {mfi_cutoff}):** "
                + (", ".join(sorted(ua)) if ua else "none"))

    if result.hits:
        st.subheader("Donor-specific antibodies (DSA)")
        st.table([
            {
                "Donor antigen": h.donor_antigen,
                "Antibody": f"anti-{h.matched_specificity}",
                "MFI": h.mfi,
                "Match": h.match_level,
            }
            for h in result.hits
        ])
    else:
        st.info("No donor-specific antibodies above the cutoff.")

    if result.unmapped_alleles:
        st.warning("Unmapped alleles (indeterminate): "
                   + ", ".join(result.unmapped_alleles))

    # --- eplet mismatch (HLAMatchmaker principle) -------------------------
    st.divider()
    st.subheader("Antigen vs eplet mismatch (HLAMatchmaker-style)")
    if not recipient_alleles:
        st.info("Enter the recipient's HLA typing above to compare eplets.")
    else:
        em = eplet_mismatch(donor, recipient)
        st.table([
            {
                "Locus": r.locus,
                "Antigen MM": r.antigen_mismatches,
                "Eplet MM": r.eplet_mismatches,
                "Risk": r.risk,
                "Mismatched eplets": ", ".join(r.mismatched_eplets) or "-",
            }
            for r in em.loci
        ])
        if em.unmapped_alleles:
            st.warning("No eplet data — affected loci are indeterminate: "
                       + ", ".join(em.unmapped_alleles))
        st.caption("A donor eplet counts as a mismatch only if the recipient carries it "
                   "on none of their own same-class alleles. Eplet tables and risk "
                   "cut-offs here are ILLUSTRATIVE teaching data, not the HLA Eplet "
                   "Registry; real use requires registry data and locally validated "
                   "thresholds.")
