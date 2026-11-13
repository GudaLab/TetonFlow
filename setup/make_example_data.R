# =====================================================================
# TetonFlow :: setup/make_example_data.R  --  RETIRED
#
# This script built the earlier built-in example: about 8% of the run's
# cells sampled from every one of its 144 imaging fields, with no images.
# The example is now whole imaging fields with their Cell Painting images
# and segmentation masks (example_data/images/), and a sampled table
# written beside those images would no longer match them -- the viewer
# would outline cells the table does not have.
#
# The example is built by setup/make_example_data.py:
#
#   python setup/make_example_data.py example_data/hela_lpp --example hela_lpp
#   python setup/make_example_data.py example_data/a549_crispr --example a549_crispr
#
# global.R does not source setup/, so this file is inert; it stops with
# the instruction above if run.
# =====================================================================
stop(paste("setup/make_example_data.R is retired: the examples now carry images.",
           "Build one with: python setup/make_example_data.py example_data/hela_lpp",
           "--example hela_lpp"), call. = FALSE)
