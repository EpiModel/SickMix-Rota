# Starting values for the maximum likelihood fit, on the original scale.
# 01-fit_mle.R uses the row whose start_id matches the START_ID env var, and
# 01b-select_mle.R keeps the start with the lowest NLL for each model and
# contact matrix expansion. Each value must satisfy the constraints of the
# transforms in likl_function: beta_0 > 0, phi in (0, 1), amplitude in
# (0, 0.25), disperse_par > 0. phi is the seasonal peak as a fraction of the
# model year, which starts in July, so 0.65 is a peak in late February.
#
# Starts 2 and 3 are the old warm starts, written out here so that no fit
# reads files from data/archive/. Both are fits from before the contact
# matrix fix, which gives children under 5 about five times more contacts and
# could lower beta_0. Along the slice phi = 0.65, amplitude = 0.07,
# disperse_par = 5 (30 years, 11/19/26), the NLL is lowest near beta_0 = 0.027
# for the naive model under either expansion and above 0.033 for the dynamic
# model, so starts 4 to 6 spread beta_0 from 0.022 to 0.036 and vary the
# other three parameters over the range of earlier fits.
mle_starts <- data.frame(
  start_id = 1:6,
  beta_0 = c(0.03, 0.02931076, 0.03291491, 0.022, 0.025, 0.036),
  phi = c(0.5, 0.6790609, 0.6270555, 0.65, 0.60, 0.70),
  amplitude = c(0.05, 0.06827617, 0.07928223, 0.07, 0.10, 0.05),
  disperse_par = c(1, 4.811592, 7.531913, 5, 3, 10),
  note = c(
    "Kayoko's fallback start",
    "naive fit of 3/18/26 (profiles_naive_20260318.rds, row 18), before the matrix fix",
    "dynamic fit of 4/2/26 (profiles_driven_20260402.rds, row 132), before the matrix fix",
    "lower beta_0, near the shape of the old fits",
    "intermediate beta_0, earlier peak, larger amplitude, more overdispersion",
    "higher beta_0, later peak, less overdispersion"
  )
)
