import warnings

import numpy as np
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------- Settings ----------------
# FILENAME = "C:/Users/blake/Documents/Fall 2026/BurnHubs2026/Data/copenhagen_contact_mat.csv"
FILENAME = Path(__file__).resolve().parent / "copenhagen_contact_mat.csv"
conv = 1 / 60   # converts a raw matrix in minutes to an entry in hours
NUM_SIMS = 100
max_days = 200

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
        contacts[k] = C * conv
        np.fill_diagonal(contacts[k], 0)  # no self loops

    return contacts[1:]  # drop day 0, as in the original script


def outbreak_sim(contacts, hour_infx_rate, gamma, initial_infected, max_days, rng=None):
    rng = rng or np.random.default_rng()
    D, N, _ = contacts.shape

    # track the state and recovery time of all 680 nodes
    state = np.zeros(N, dtype=int)  # 0 = S, 1 = I, 2 = R
    recovery_time = np.full(N, np.nan)

    # track the number of infected individuals and r_eff at each time step
    num_infected = np.zeros(max_days, dtype = int)
    r_eff = np.full(max_days + 1, np.nan)

    # randomly infect the "seeds" of the infection
    initial_ids = rng.choice(N, size=initial_infected, replace=False)
    state[initial_ids] = 1
    recovery_time[initial_ids] = rng.geometric(gamma, size=initial_infected)

    for day in range(max_days):
        C = contacts[day % D]
        infected = state == 1
        susceptible = state == 0

        # record the number of infected inidividuals
        n_inf = np.count_nonzero(infected)
        num_infected[day] = sum(infected)

        # calculate probability of infection of all other nodes
        beta = 1 - np.exp(-hour_infx_rate * C[:, infected].sum(axis=1))
        new_infections = susceptible & (rng.random(N) < beta)
        n_new = np.count_nonzero(new_infections)

        if n_inf > 0:
            r_eff[day] = (1 / gamma) * n_new / n_inf

        # keep track of recovered individuals too
        new_recoveries = infected & (recovery_time <= day + 1)
        state[new_infections] = 1
        state[new_recoveries] = 2

        if n_new > 0:
            recovery_time[new_infections] = day + 1 + rng.geometric(gamma, size=n_new)

    epidemic_size = np.sum(state != 0)
    # return total epidemic size (scalar), r_eff (one value for each day), and num_infected (one value for each day)
    return epidemic_size, r_eff, num_infected


# Cached: same inputs -> same stored results, so the app only recomputes when a parameter changes.
# The leading underscore tells Streamlit not to try to hash the big contacts array.
@st.cache_data(show_spinner="Running simulations...")
def run_simulations(_contacts, lamb, gamma, n_init, max_days, num_sims):
    rng = np.random.default_rng()
    sizes, r_effs, infx_ts = [], [], []
    for _ in range(num_sims):
        size, r_eff, num_infected = outbreak_sim(_contacts, lamb, gamma, n_init, max_days, rng)
        sizes.append(size)
        r_effs.append(r_eff)
        infx_ts.append(num_infected)
    return np.array(sizes), np.array(r_effs), np.array(infx_ts) 


# ---------------- Layout ----------------
contacts = load_contact_network(FILENAME)
D, N, _ = contacts.shape

st.title("Disease Outbreak Simulator: Temporally Dependent Network")
st.markdown("##### How does an epidemic spread through a network where contacts change every day?")

left, right = st.columns([2, 3])

with left:
    # Info box about the data
    st.info(
        f"**About the data**\n\n"
        "The data used comes from a study on contact patterns in a Copenhagen university (Sapiezynski et al., 2019). " \
        "This study tracked 680 participants over 28 days by using smartphones which scanned for nearby devices every five minutes. " \
        "If another device was nearby, an edge between these nodes was established. "
        "Then, we consider how a disease might spread through this population. " \
        "The parameters for the disease can be controlled below, with diagonstic plots appearing on the right."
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
        f"P(infection after 1 hour of contact): {1 - np.exp(-lamb):.2%}  \n"
        f"P(infection after 6 hours of contact): {1 - np.exp(-6*lamb):.2%}  \n"
        f"P(infection after 1 day of contact): {1 - np.exp(-24*lamb):.2%}  \n"


    )

total_infected, r_effs, infx_ts = run_simulations(contacts, lamb, gamma, int(n_init), max_days, NUM_SIMS)

# find the ideal day to stop at:
infx_test = infx_ts[:, 28:]
active_days = np.nonzero(infx_test.mean(axis=0) >= 0.5)[0]
stop_idx = min(max_days, active_days.max() + 28 + 1 + 3)  if active_days.size else 1 

r_effs = r_effs[:, :stop_idx]
infx_ts = infx_ts[:, :stop_idx]

with right:
    # ---- Plot 1: epidemic size distribution ----
    mean_size = total_infected.mean()
    fig1, ax1 = plt.subplots(figsize=(10, 4))

    ax1.hist(total_infected, bins=np.linspace(0, N, 69), density=False,
         color="blue", alpha=0.6, edgecolor="white")
    ax1.axvline(mean_size, color="red", linestyle="--", lw=2, label=f"Mean = {mean_size:.1f}")
    ax1.set_xlim(0, N)
    ax1.set_title("Distribution of Epidemic Sizes: 100 simulations")
    ax1.set_xlabel("Final Epidemic Size")
    ax1.set_ylabel("Number of Simulations")
    ax1.legend()
    ax1.grid(axis="y", alpha=0.3)
    st.pyplot(fig1)
    plt.close(fig1)

    # ---- Plot 2: R_eff over time ----
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)  # all-NaN days
        median_r_eff = np.nanmedian(r_effs, axis=0)
        median_infx  = np.nanmedian(infx_ts, axis=0)

    fig2, ax2 = plt.subplots(figsize=(10, 4))
    ax2.plot(r_effs.T, alpha=0.1, color="blue")
    ax2.plot(median_r_eff, color="black", lw=1.5, label="Median")
    ax2.set_title("R_eff distribution over time")
    ax2.set_xlabel("Day")
    ax2.set_ylabel("R Effective")
    ax2.legend()
    ax2.grid(axis="y", alpha=0.3)
    st.pyplot(fig2)
    plt.close(fig2)

    fig3, ax3 = plt.subplots(figsize=(10, 4))
    ax3.plot(infx_ts.T, alpha=0.1, color="blue")
    ax3.plot(median_infx, color="black", lw=1.5, label="Median")
    ax3.set_title("Number of infected individuals during each day")
    ax3.set_xlabel("Day")
    ax3.set_ylabel("Number of Infected Individuals")
    ax3.legend()
    ax3.grid(axis="y", alpha=0.3)
    st.pyplot(fig3)
    plt.close(fig3)

with left:
    major = np.mean(total_infected > 0.10 * N)   # "major outbreak" = infects >10% of people
    peak_days = np.argmax(infx_ts, axis=1)     # peak R_eff day for each simulation
    peak_infx = np.max(infx_ts, axis = 1)
    median_peak_day = np.median(peak_days)
    median_peak_infx = np.median(peak_infx)
    if stop_idx == max_days:
        last_day = stop_idx
    else:
        last_day = stop_idx - 5
    st.success(
        f"**Summary statistics**\n\n"
        f"- Mean final size: {total_infected.mean():.1f} ({total_infected.mean() / N:.0%} of population)\n"
        f"- Major outbreaks (>10% infected): {major:.0%} of runs\n"
        f"- Median peak day of the epidemic: Day {median_peak_day:.1f} ({median_peak_infx} infected individuals) \n"
        f"- Epidemic has died (average of <0.5 infected individuals) by day {last_day}"
    )

st.info("To simulate this epidemic, we use a stochastic SIR model. Each node is placed in either S (susceptible), I (infected), or R (recovered) "
        "based on the contacts it experienced. The contact matrix is cycled to allow for epidemics that last longer than 28 days."
        "The maximum number of days is set to 100, but most combinations of parameters create an outbreak that dies well before 100 days."
        "Code and a final report can be viewed at the Github link below. More info on the dataset used can also be found below")
col1, col2 = st.columns(2)
col1.link_button("GitHub Repo", "https://github.com/blakemus22/BurnHubs2026", use_container_width=True)
col2.link_button("Dataset", "https://www.nature.com/articles/s41597-019-0325-x", use_container_width=True)