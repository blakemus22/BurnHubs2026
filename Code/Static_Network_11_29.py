
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# INPUTS

FILENAME = "copenhagen_contact_mat.csv"
p = 1
GAMMA = 0.2
INITIAL_INFECTED = 5
chosen_day = 1
NUM_SIMS = 100

all_histories = []
weekend_histories = []
weekday_histories = []
weekend_infected = []
weekday_infected= []
total_infected = []

weekend_mean_curves = []
weekday_mean_curves = []

weekend_days = []
weekday_days = []

def load_contact_network(filename):

    df = pd.read_csv(filename)

    person_ids = np.sort(df["i"].unique())
    days = np.sort(df["day"].unique())

    contact_cols = [f"j_{i}" for i in person_ids]

    N = len(person_ids)
    contacts = np.zeros((len(days), N, N), dtype=float)

    for k, day in enumerate(days):
        daily = (df.loc[df["day"] == day].set_index("i").reindex(person_ids))

        C = daily[contact_cols].to_numpy(dtype=float)
        contacts[k] = C / 288

        np.fill_diagonal(contacts[k], 0) # No self loops

    return contacts


def outbreak_sim_static(contacts,p,gamma,initial_infected,chosen_day):

    rng = np.random.default_rng()

    D, N, N2 = contacts.shape
    
    C = contacts[chosen_day]
    
    max_days = D

    state = np.zeros(N, dtype=int) # 0 is sus, 1 is infected, 2 is recovered

    infection_day = np.full(N, np.nan)
    recovery_time = np.full(N, np.nan)

    initial_ids = rng.choice(N, size=initial_infected,replace=False)

    state[initial_ids] = 1
    infection_day[initial_ids] = 0

    recovery_time[initial_ids] = 1/gamma #rng.exponential(scale = 1/gamma, size=initial_infected)

    records = []

    r_eff = np.zeros(max_days + 1)

    for day in range(max_days + 1):

        records.append({ "day": day,"S": np.sum(state == 0),"I": np.sum(state == 1),"R": np.sum(state == 2)})

        if day == max_days:
            break

        infected = (state == 1)
        susceptible = (state == 0)

        beta = p * C[:, infected].sum(axis=1)

        new_infections = (susceptible & (rng.random(N) < beta))
        state[new_infections] = 1
        infection_day[new_infections] = day + 1

        r_eff[day] = 1/gamma * new_infections.sum() / np.count_nonzero(infected) if np.count_nonzero(infected) > 0 else 0
        
        new_recoveries = (infected & (recovery_time <= day + 1))
        state[new_recoveries] = 2

        n_new = np.count_nonzero(new_infections)

        if n_new > 0:
            recovery_time[new_infections] = (day + 1 + 1/gamma)

    history = pd.DataFrame(records)

    return history, r_eff


contacts = load_contact_network(FILENAME)

contacts = contacts[1:]

for day in range(28):

    total_infected = []
    network_r_eff = []

    for sim in range(NUM_SIMS):

        history, r_eff = outbreak_sim_static(contacts, p, GAMMA, INITIAL_INFECTED, day)

        network_r_eff.append(r_eff)

        infected = history["I"].iloc[-1] + history["R"].iloc[-1]
        total_infected.append(infected)

        if day % 7 == 0 or day % 7 == 6:
            weekend_infected.append(infected)
            weekend_histories.append(history)
        else:
            weekday_infected.append(infected)
            weekday_histories.append(history)

    network_r_eff = np.array(network_r_eff)
    valid = np.sum(~np.isnan(network_r_eff), axis=0)
    mean_r_eff = np.divide(np.nansum(network_r_eff, axis=0),valid,where=valid > 0)

    if day % 7 == 0 or day % 7 == 6:
        weekend_mean_curves.append(mean_r_eff)
        weekend_days.append(day + 1)
    else:
        weekday_mean_curves.append(mean_r_eff)
        weekday_days.append(day + 1)

weekend_mean_curves = np.array(weekend_mean_curves)
weekday_mean_curves = np.array(weekday_mean_curves)

weekend_infected = np.array(weekend_infected)
weekday_infected = np.array(weekday_infected)

weekend_weights = np.ones(len(weekend_infected)) / (8*NUM_SIMS)
weekday_weights = np.ones(len(weekday_infected)) / (20*NUM_SIMS)

# Distribution Curves

bins = np.linspace(0, 500, 31)

plt.figure(figsize=(10,6))
plt.hist(weekend_infected,weights=weekend_weights, bins=bins, edgecolor="black", color="darkviolet")
plt.title("Distribution of Epidemic Sizes: Weekend Static Network")
plt.figtext(0.5, 0.01,f"p = {p:.3f} | Gamma = {GAMMA:.2f} | Simulations per Day = {NUM_SIMS}",ha="center")
plt.xlabel("Total Infected")
plt.ylabel("Frequency")
plt.xlim(0, 500)
plt.ylim(0, 1)
plt.grid(axis="y", alpha=0.3)
plt.tight_layout(rect=[0, 0.05, 1, 1])
plt.show()


plt.figure(figsize=(10,6))
plt.hist(weekday_infected,weights=weekday_weights, bins=bins, edgecolor="black", color="darkviolet")
plt.title("Distribution of Epidemic Sizes: Weekday Static Network")
plt.figtext(0.5, 0.01,f"p = {p:.3f} | Gamma = {GAMMA:.2f} | Simulations per Day = {NUM_SIMS}",ha="center")
plt.xlabel("Total Infected")
plt.ylabel("Frequency")
plt.xlim(0, 500)
plt.ylim(0, 1)
plt.grid(axis="y", alpha=0.3)
plt.tight_layout(rect=[0, 0.05, 1, 1])
plt.show()

# R_eff Curves

plt.figure(figsize=(12, 6))

time = np.arange(1, weekend_mean_curves.shape[1] + 1)

for i, curve in enumerate(weekend_mean_curves):
    plt.plot(time,curve,alpha=0.1,linewidth=1,color="darkviolet")

valid = np.sum(~np.isnan(weekend_mean_curves), axis=0)

weekend_overall_mean = np.divide(np.nansum(weekend_mean_curves, axis=0),valid,where=valid > 0)

plt.plot(time,weekend_overall_mean,color="black",linewidth=2,label="Overall Weekend Mean")
plt.axhline(1,color="red",linestyle="--",label="$R_{eff}=1$")
plt.title("Mean $R_{eff}$ by Weekend Contact Network")
plt.xlabel("Simulation Day")
plt.ylabel("$R_{eff}$")
plt.grid(alpha=0.3)
plt.figtext(0.5, 0.01,f"p = {p:.3f} | Gamma = {GAMMA:.2f} | Simulations per Day = {NUM_SIMS}",ha="center")
plt.tight_layout(rect=[0, 0.05, 1, 1])
plt.show()


plt.figure(figsize=(12, 6))

time = np.arange(1, weekday_mean_curves.shape[1] + 1)

for i, curve in enumerate(weekday_mean_curves):
    plt.plot(time,curve,alpha=0.1,linewidth=1,color="darkviolet")

valid = np.sum(~np.isnan(weekday_mean_curves), axis=0)

weekday_overall_mean = np.divide(np.nansum(weekday_mean_curves, axis=0),valid,where=valid > 0)

plt.plot(time,weekday_overall_mean,color="black",linewidth=2,label="Overall Weekend Mean")
plt.axhline(1,color="red",linestyle="--",label="$R_{eff}=1$")
plt.title("Mean $R_{eff}$ by Weekday Contact Network")
plt.xlabel("Simulation Day")
plt.ylabel("$R_{eff}$")
plt.grid(alpha=0.3)
plt.figtext(0.5, 0.01,f"p = {p:.3f} | Gamma = {GAMMA:.2f} | Simulations per Day = {NUM_SIMS}",ha="center")
plt.tight_layout(rect=[0, 0.05, 1, 1])
plt.show()

