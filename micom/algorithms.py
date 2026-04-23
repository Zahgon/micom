"""Implements additional analysis algorithms for communities."""

import logging
import pandas as pd
import numpy as np
from micom.util import load_model

logger = logging.getLogger(__name__)


def jaccard(inclusion):
    """Calculate jaccard distances for a community."""
    pass


def euclidean(inclusion):
    """Calculate euclidean distances for a community."""
    pass


def reaction_matrix(files):
    """Create a matrix of reactions x models."""
    pass


def metabolic_dist(reactions, metric=jaccard):
    """Calculate the metabolic distances between all members."""
    pass
