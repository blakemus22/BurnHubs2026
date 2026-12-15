import warnings

import numpy as np
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

# ---------------- Settings ----------------
FILENAME = "C:/Users/blake/Documents/Fall 2026/BurnHubs2026/Data/copenhagen_contact_mat.csv"
HOURS_PER_ENTRY = 1 / 60   # converts a raw matrix entry to hours of contact (your current C / 24)
NUM_SIMS = 100

st.set_page_config(page_title="Outbreak Simulator", layout="wide")


# ---------------- Data + model ----------------
@st.cache_resource(show_spinner="Loading contact network...")
def load_contact_network(filename):
    df = pd.read_csv(filename)

    person_ids = np.sort(df["a"].unique())
    days = np.sort(df["day"].unique())
    contact_cols = [f"j_{i}" for i in person_ids]
    N = len(person_ids)

    assert set(contact_cols) == {c for c in df.columns if c.startswith("j_")}
    assert (df.groupby("day")["a"].nunique() == N).all()
    assert not df.duplicated(["a", "day"]).any()

    contacts = np.zeros((len(days), N, N), dtype=float)
    for k, day in enumerate(days):
        daily = df.loc[df["day"] == day].set_index("a").reindex(person_ids)
        C = np.nan_to_num(daily[contact_cols].to_numpy(dtype=float))
        contacts[k] = C * HOURS_PER_ENTRY
        np.fill_diagonal(contacts[k], 0)  # no self loops

    return contacts[1:]  # drop day 0, as in the original script


def outbreak_sim(contacts, hour_infx_rate, gamma, initial_infected, rng=None):
    rng = rng or np.random.default_rng()
    D, N, _ = contacts.shape

    state = np.zeros(N, dtype=int)  # 0 = S, 1 = I, 2 = R
    recovery_time = np.full(N, np.nan)

    initial_ids = rng.choice(N, size=initial_infected, replace=False)
    state[initial_ids] = 1
    recovery_time[initial_ids] = rng.geometric(gamma, size=initial_infected)

    r_eff = np.full(D + 1, np.nan)

    for day in range(D):
        C = contacts[day]
        infected = state == 1
        susceptible = state == 0
        n_inf = np.count_nonzero(infected)

        beta = 1 - np.exp(-hour_infx_rate * C[:, infected].sum(axis=1))
        new_infections = susceptible & (rng.random(N) < beta)
        n_new = np.count_nonzero(new_infections)

        if n_inf > 0:
            r_eff[day] = (1 / gamma) * n_new / n_inf

        new_recoveries = infected & (recovery_time <= day + 1)
        state[new_infections] = 1
        state[new_recoveries] = 2

        if n_new > 0:
            recovery_time[new_infections] = day + 1 + rng.geometric(gamma, size=n_new)

    epidemic_size = np.sum(state != 0)
    return epidemic_size, r_eff


# Cached: same inputs -> same stored results, so the app only recomputes when a parameter changes.
# The leading underscore tells Streamlit not to try to hash the big contacts array.
@st.cache_data(show_spinner="Running simulations...")
def run_simulations(_contacts, lamb, gamma, n_init, num_sims):
    rng = np.random.default_rng()
    sizes, r_effs = [], []
    for _ in range(num_sims):
        size, r_eff = outbreak_sim(_contacts, lamb, gamma, n_init, rng)
        sizes.append(size)
        r_effs.append(r_eff)
    return np.array(sizes), np.array(r_effs)  # shapes: (num_sims,), (num_sims, D + 1)


# ---------------- Layout ----------------
contacts = load_contact_network(FILENAME)
D, N, _ = contacts.shape

st.title("Disease Outbreak Simulator")
st.markdown("##### Stochastic SIR model on a time-varying contact network")

left, right = st.columns([1, 2])

with left:
    # Info box about the data
    st.info(
        f"**About the data**\n\n"
        f"- Copenhagen contact network\n"
        f"- {N} individuals\n"
        f"- {D} days of contact data\n"
        f"- {NUM_SIMS} simulations per run"
    )

    # A form groups the inputs so the app only reruns when you press the button
    with st.form("params"):
        gamma = st.slider("Recovery rate γ (per day)", 0.05, 1.0, 0.2, 0.05)
        n_init = st.number_input("Initial infected", min_value=1, max_value=N, value=3, step=1)
        lamb = st.number_input(
            "Transmission rate λ (per hour of contact)",
            min_value=0.0001, max_value=1.0, value=0.010, step=0.001, format="%.4f",
        )
        st.form_submit_button("Run simulation")

    st.caption(
        f"Mean infectious period: {1 / gamma:.1f} days  \n"
        f"P(infection after 1 hour of contact): {1 - np.exp(-lamb):.2%}"
    )

total_infected, r_effs = run_simulations(contacts, lamb, gamma, int(n_init), NUM_SIMS)

with right:
    # ---- Plot 1: epidemic size distribution ----
    mean_size = total_infected.mean()
    fig1, ax1 = plt.subplots(figsize=(10, 4.5))

    if np.unique(total_infected).size > 1:  # KDE fails if every run has the same size
        x = np.linspace(0, N, 500)
        kde = gaussian_kde(total_infected)
        ax1.plot(x, kde(x), color="blue", lw=2)
        ax1.fill_between(x, kde(x), color="blue", alpha=0.3)

    ax1.axvline(mean_size, color="red", linestyle="--", lw=2, label=f"Mean = {mean_size:.1f}")
    ax1.set_xlim(0, N)
    ax1.set_title("Distribution of Epidemic Sizes")
    ax1.set_xlabel("Final Epidemic Size")
    ax1.set_ylabel("Density")
    ax1.legend()
    ax1.grid(axis="y", alpha=0.3)
    st.pyplot(fig1)
    plt.close(fig1)

    # ---- Plot 2: R_eff over time ----
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)  # all-NaN days
        median_r_eff = np.nanmedian(r_effs, axis=0)

    fig2, ax2 = plt.subplots(figsize=(10, 4.5))
    ax2.plot(r_effs.T, alpha=0.1, color="blue")
    ax2.plot(median_r_eff, color="black", lw=1.5, label="Median")
    ax2.set_title("R_eff distribution over time")
    ax2.set_xlabel("Day")
    ax2.set_ylabel("R Effective")
    ax2.legend()
    ax2.grid(axis="y", alpha=0.3)
    st.pyplot(fig2)
    plt.close(fig2)