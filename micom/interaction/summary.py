"""Functions to summarize interactions over all metabolites."""

import pandas as pd


def _summarize(ints: pd.DataFrame) -> pd.DataFrame:
    """Summarize the overall interactions."""
    pass


def summarize_interactions(ints: pd.DataFrame) -> pd.DataFrame:
    """Summarize interactions to key quantities.

    Arguments
    ---------
    ints : pandas.DataFrame
        The interactions for individual metabolites calculated before.

    Returns
    -------
    pandas.DataFrame
        The summarized interactions contaning the total flux, mass flux, carbon flux,
        nitrogen flux and number of interactions between any pair of taxa in that
        sample.
    """
    return (
        ints.groupby(["sample_id", "focal", "partner"])
        .apply(_summarize)
        .reset_index()
        .drop("level_4", axis=1)
    )
