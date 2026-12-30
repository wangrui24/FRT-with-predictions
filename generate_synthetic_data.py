"""Generate 400 rows using the ds-wgan package.

Install once:
    python3 -m pip install git+https://github.com/gsbDBI/ds-wgan
Run:
    python3 generate_synthetic_data.py

Input: ACTG175.csv with covariates, arms (treatment), and cd420 (outcome).
Only treatment arms 0 and 1 are used to fit all models.
Outputs:
    dat_synthetic.csv: 400 rows with id, covariates, Y0, and Y1.
    dat_synthetic_X_only.csv: the same ids and covariates, without outcomes.

The first WGAN generates all 15 covariates jointly. The second WGAN generates
outcomes conditional on these covariates and arms. No input rows are resampled.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
import wgan

# Settings: generate both potential outcomes for each synthetic unit.
N = 400
SEED = 123
EPOCHS = 1000
FOLDER = Path(__file__).resolve().parent
np.random.seed(SEED)
torch.manual_seed(SEED)
assert N >= 4, "N must be at least 4."

# 1. Read observed data. Selecting named columns ignores the R row numbers.
x_columns = ["age", "wtkg", "hemo", "homo", "drugs", "karnof", "oprior",
    "z30", "zprior", "race", "gender",
    "strat", "symptom", "cd40", "cd80"]
continuous_columns = ["age", "wtkg", "cd40", "cd80"]
categorical_columns = [column for column in x_columns if column not in continuous_columns]
real = pd.read_csv(FOLDER / "ACTG175.csv", usecols=x_columns + ["arms", "cd420"])
real = real.loc[real["arms"].isin([0, 1])].copy()

# 2. Jointly generate all 15 covariates.
# Categorical covariates retain their discrete levels.
# Empty context means we generate X without conditioning on anything.
wrapper_x = wgan.DataWrapper(
    real,
    continuous_vars=continuous_columns,
    categorical_vars=categorical_columns,
    context_vars=[],
)
specs_x = wgan.Specifications(
    wrapper_x,
    batch_size=64,
    max_epochs=EPOCHS,
    generator_d_hidden=[64, 64],
    critic_d_hidden=[64, 64],
    generator_dropout=0,
    device="cpu",
    print_every=200,
)
generator_x = wgan.Generator(specs_x)
critic_x = wgan.Critic(specs_x)
x_scaled, empty_context = wrapper_x.preprocess(real)
print("Training the covariate model...")
wgan.train(generator_x, critic_x, x_scaled, empty_context, specs_x)

# 3. Train the outcome WGAN on cd420, conditional on the REAL X and arms.
# Only cd420 is generated; X and arms are its inputs (the 'context').
# DataWrapper handles scaling before training and restores the original units.
wrapper = wgan.DataWrapper(
    real,
    continuous_vars=["cd420"],
    categorical_vars=[],
    context_vars=x_columns + ["arms"],
)

# The generator produces outcomes; the critic helps it match the real data.
# These settings are starting values, not a guarantee of a good distribution fit.
specs = wgan.Specifications(
    wrapper,
    batch_size=64,
    max_epochs=EPOCHS,
    generator_d_hidden=[64, 64],
    critic_d_hidden=[64, 64],
    generator_dropout=0,
    device="cpu",
    print_every=200,
)
generator = wgan.Generator(specs)
critic = wgan.Critic(specs)
y_scaled, context = wrapper.preprocess(real)
print("Training the outcome model...")
wgan.train(generator, critic, y_scaled, context, specs)

# 4. Generate 400 new covariate rows.
# The empty frame supplies only the desired number of rows, not any real X.
generator_x.eval()
with torch.no_grad():
    synthetic = wrapper_x.apply_generator(generator_x, pd.DataFrame(index=range(N)))
synthetic = synthetic[x_columns].copy()
# CD8 counts cannot be negative; also use the corrected values for outcomes.
synthetic["cd80"] = synthetic["cd80"].clip(lower=0)
synthetic[categorical_columns] = synthetic[categorical_columns].astype(int)

# 5. Use the SAME covariates twice: once with arms=0 and once with arms=1.
# Each call draws fresh noise, so Y0 and Y1 are conditionally independent given X.
# This pairing is a simulation assumption: observed data cannot identify the
# dependence between a person's two potential outcomes.
# A causal interpretation also requires consistency, overlap, and randomization
# or no unmeasured confounding given X. These are simulated counterfactuals.
generator.eval()
with torch.no_grad():
    for treatment in [0, 1]:
        inputs = synthetic[x_columns].copy()
        inputs["arms"] = treatment
        generated = wrapper.apply_generator(generator, inputs)
        synthetic[f"Y{treatment}"] = generated["cd420"].to_numpy()

# 6. Add sequential IDs for export only; IDs are not model inputs.
synthetic = synthetic[x_columns + ["Y0", "Y1"]].copy()
synthetic.insert(0, "id", np.arange(1, N + 1))
if not np.isfinite(synthetic.to_numpy()).all():
    raise ValueError("Generated non-finite values; inspect training before saving.")
synthetic.to_csv(FOLDER / "dat_synthetic.csv", index=False)
synthetic[["id"] + x_columns].to_csv(
    FOLDER / "dat_synthetic_X_only.csv", index=False,
)

# 7. A basic comparison. Also inspect conditional patterns and try other seeds
# before relying on the fitted distribution.
# In particular, check that generated X stays in regions supported by real X.
print("\nCovariate means and standard deviations (real versus generated):")
print(pd.DataFrame({
    "real_mean": real[x_columns].mean(),
    "generated_mean": synthetic[x_columns].mean(),
    "real_sd": real[x_columns].std(),
    "generated_sd": synthetic[x_columns].std(),
}).round(3))
print("\nOriginal outcome by treatment:")
print(real.groupby("arms")["cd420"].agg(["mean", "std"]))
print("\nSynthetic potential outcomes:")
print(synthetic[["Y0", "Y1"]].agg(["mean", "std"]))
print(f"\nSaved {N} rows to {FOLDER / 'dat_synthetic.csv'}")
print(f"Saved {N} rows of IDs and covariates to {FOLDER / 'dat_synthetic_X_only.csv'}")
