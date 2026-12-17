import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

#INPUTS

FILENAME = Path(__file__).resolve().parent.parent / "Data" / "copenhagen_contact_mat_old.csv"
p = 1 # Probability of transmission: Beta = p*C
GAMMA = 0.2
INITIAL_INFECTED = 5
N_DAYS = 100 # Total simulated days; the contact networks are cycled to reach this

NUM_SIMS = 1000

all_histories = []
total_infected = []

def load_contact_network(filename):

    df = pd.read_csv(filename)

    id_col = "i" if "i" in df.columns else "a"  # old CSV uses "i", new CSV uses "a"

    person_ids = np.sort(df[id_col].unique())
    days = np.sort(df["day"].unique())

    contact_cols = [f"j_{i}" for i in person_ids]

    N = len(person_ids)
    contacts = np.zeros((len(days), N, N), dtype=float)

    for k, day in enumerate(days):
        daily = (df.loc[df["day"] == day].set_index(id_col).reindex(person_ids))

        C = daily[contact_cols].to_numpy(dtype=float)
        contacts[k] = C / 288

        np.fill_diagonal(contacts[k], 0) # No self loops

    return contacts


def outbreak_sim(contacts,p,gamma,initial_ids,n_days):

    rng = np.random.default_rng()

    D, N, N2 = contacts.shape  # D = length of one contact cycle

    max_days = n_days

    state = np.zeros(N, dtype=int) # 0 is sus, 1 is infected, 2 is recovered

    infection_day = np.full(N, np.nan)
    recovery_time = np.full(N, np.nan)

    state[initial_ids] = 1
    infection_day[initial_ids] = 0

    recovery_time[initial_ids] = 1/gamma #rng.exponential(scale = 1/gamma, size=len(initial_ids))

    records = []

    r_eff = np.full(max_days + 1, np.nan)  # nan = undefined (nobody infected)

    for day in range(max_days + 1):

        records.append({ "day": day,"S": np.sum(state == 0),"I": np.sum(state == 1),"R": np.sum(state == 2)})

        if day == max_days:
            break

        C = contacts[day % D]  # repeat the contact cycle once it runs out

        infected = (state == 1)
        susceptible = (state == 0)

        force_infection = p * C[:, infected].sum(axis=1)
        p_infection = 1 - np.exp(-force_infection)  # keeps probability <= 1 (same as Static_Network.py)

        new_infections = (susceptible & (rng.random(N) < p_infection))
        state[new_infections] = 1
        infection_day[new_infections] = day + 1

        n_infected = np.count_nonzero(infected)
        if n_infected > 0:
            r_eff[day] = (1/gamma) * new_infections.sum() / n_infected


        new_recoveries = (infected & (recovery_time <= day + 1))
        state[new_recoveries] = 2

        n_new = np.count_nonzero(new_infections)

        if n_new > 0:
            recovery_time[new_infections] = (day + 1/gamma + 1)

    epidemic_size = np.sum(state == 2) + np.sum(state == 1)


    history = pd.DataFrame(records)

    return history, epidemic_size, r_eff

contacts = load_contact_network(FILENAME)

# Seed: the INITIAL_INFECTED people with the highest mean daily contact rate over all 28 days
# (row sum of each day's matrix = person i's total contact rate that day, then averaged over days)
mean_contact_rate = contacts.sum(axis=2).mean(axis=0)
seed_ids = np.argsort(mean_contact_rate)[::-1][:INITIAL_INFECTED]
print(f"Seed ids (row index): {seed_ids}, mean contact rates: {np.round(mean_contact_rate[seed_ids], 3)}")

contacts = contacts[1:]

for sim in range(NUM_SIMS):
    history, epidemic_size, r_eff = outbreak_sim(contacts, p, GAMMA, seed_ids, N_DAYS)
    history["R_eff"] = r_eff
    history["sim"] = sim

    total_infected.append(epidemic_size)
    all_histories.append(history)

total_infected = np.array(total_infected)
all_runs = pd.concat(all_histories, ignore_index=True)

max_infected = max(np.max(total_infected),1)
bins = np.linspace(0,max_infected,40)

plt.figure(figsize=(10,6))

plt.hist(total_infected, bins=bins, density=True, alpha=0.7, color="darkviolet", edgecolor="black")
#plt.title("Distribution of Epidemic Sizes: Temporal Superspreaders", fontsize=18)
plt.xlim(0,500)
plt.axvline(np.mean(total_infected), color = 'red', linestyle = "--", linewidth = 2)
plt.xlabel("Total Infected", fontsize=18)
plt.ylabel("Density", fontsize=18)
plt.ylim(0, 0.05)
plt.grid(axis="y", alpha=0.3)
plt.tight_layout(rect=[0,0.05,1,1])
plt.show()


plt.figure(figsize=(10,6))
#plt.title("$R_{eff}$" " distribution over time: Temporal Superspreaders", fontsize=18)
for sim in range(NUM_SIMS):
    run = all_histories[sim]
    plt.plot(run["day"], run["R_eff"], alpha=0.01, color="darkviolet")
median_r_eff = all_runs.groupby("day")["R_eff"].median()
plt.plot(median_r_eff.index, median_r_eff.values, color="black", linewidth=2, label="Median")
plt.axhline(1, color="red", linestyle="--", label="R = 1")
plt.xlabel("Simulation Day", fontsize=18)
plt.ylabel("$R_{eff}$", fontsize=18)
plt.xlim(0,28)
plt.ylim(0,15)
#plt.legend()
plt.grid(axis="y", alpha=0.3)
plt.tight_layout(rect=[0,0.05,1,1])
plt.show()


N_PEOPLE = contacts.shape[1]
took_off = total_infected > 0.1 * N_PEOPLE  # "major outbreak" = more than 10% infected
print(f"Runs: {NUM_SIMS}, population: {N_PEOPLE}")
print(f"Fraction of runs that took off (>10% infected): {took_off.mean():.2f}")
if took_off.any():
    print(f"Median final size when it took off: {np.median(total_infected[took_off]):.0f}")