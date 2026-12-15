import numpy as np
import pandas as pd
import streamlit as st
import matplotlib
matplotlib.use('TkAgg') 
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde


#INPUTS

# FILENAME = Path(__file__).resolve().parent / "copenhagen_contact_mat.csv"
FILENAME = "C:/Users/blake/Documents/Fall 2026/BurnHubs2026/Data/copenhagen_contact_mat.csv"
hour_infx_prob = 0.01
lamb = -np.log(1-hour_infx_prob)
GAMMA = 0.2
INITIAL_INFECTED = 3
print("Probability of infection after a day of contact:", 1-np.exp(-lamb*24))
print("Probability of infection after 8 hours of contact:", 1 - np.exp(-lamb*8))
print("Probability of infection after an hour of contact:", 1- np.exp(-lamb))
NUM_SIMS = 100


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
        daily = (df.loc[df["day"] == day].set_index("a").reindex(person_ids))

        C = np.nan_to_num(daily[contact_cols].to_numpy(dtype=float))
        contacts[k] = C / 24

        np.fill_diagonal(contacts[k], 0) # No self loops
    
    return contacts


def outbreak_sim(contacts, hour_infx_rate, gamma, initial_infected, rng=None):
    rng = rng or np.random.default_rng()
    D, N, _ = contacts.shape

    state = np.zeros(N, dtype=int)          # 0 = S, 1 = I, 2 = R
    recovery_time = np.full(N, np.nan)

    initial_ids = rng.choice(N, size=initial_infected, replace=False)
    state[initial_ids] = 1
    # infectious on days 0..G-1, same timing convention as new infections
    recovery_time[initial_ids] = rng.geometric(gamma, size=initial_infected)

    records = []
    r_eff = np.full(D + 1, np.nan)

    for day in range(D + 1):
        records.append({"day": day, "S": np.sum(state == 0),
                        "I": np.sum(state == 1), "R": np.sum(state == 2)})
        if day == D:
            break

        C = contacts[day]
        infected = (state == 1)
        susceptible = (state == 0)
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

    history = pd.DataFrame(records)
    epidemic_size = np.sum(state != 0)
    return history, epidemic_size, r_eff

contacts = load_contact_network(FILENAME)

contacts = contacts[1:]

all_histories = []
total_infected = []

for sim in range(NUM_SIMS):
    history, epidemic_size, r_eff = outbreak_sim(contacts, lamb, GAMMA, INITIAL_INFECTED)
    history["R_eff"] = r_eff
    total_infected.append(epidemic_size)
    all_histories.append(history)

total_infected = np.array(total_infected)


#----Final Epidemic Size ----# 
mean_size = total_infected.mean()

x = np.linspace(0, 680, 500)
kde = gaussian_kde(total_infected)

plt.figure(figsize=(10, 6))
plt.plot(x, kde(x), color="blue", lw=2)
plt.fill_between(x, kde(x), color="blue", alpha=0.3)
plt.axvline(mean_size, color="red", linestyle="--", lw=2,
            label=f"Mean = {mean_size:.1f}")
plt.xlim(0, 680)
plt.title("Distribution of Epidemic Sizes")
plt.xlabel("Final Epidemic Size")
plt.ylabel("Density")
plt.legend()
plt.grid(axis="y", alpha=0.3)
plt.show()

#----R effective Plot----#
r_eff_df = pd.concat(
    [all_histories[sim]["R_eff"].rename(sim) for sim in range(NUM_SIMS)],
    axis=1
)
median_r_eff = r_eff_df.median(axis=1)   # median across sims at each day

plt.figure(figsize=(10, 6))
for sim in range(NUM_SIMS):
    plt.plot(all_histories[sim]["R_eff"], alpha=0.1, color="blue")
plt.plot(median_r_eff, color="black", lw=1.5, label="Median")
plt.title("R_eff distribution over time")
plt.xlabel("Day")
plt.ylabel("R Effective")
plt.legend()
plt.grid(axis="y", alpha=0.3)
plt.show()

