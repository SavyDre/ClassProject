import itertools
from scipy.stats import norm
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
# from asammdf import MDF
from glob import glob
from datetime import datetime
import time
import math
import random
from statistics import variance
from scipy import stats
import seaborn as sns
import scipy as sp


print("Reading the measurement dataset.....")
# -----------------------------------------
# Reading the dataset for the assignment
# -----------------------------------------
# Specify the path to your Excel file
#file_path = r"C:\Users\chiem\Documents\SYS 580\Coding Assignments\Stats Assignment 1\Input Data Set.xlsx"
figureOutputFilePath = "C:\\Users\\chiem\\Documents\\SYS 580\\Coding Assignments\\Stats Assignment 2\\code output"
# Global setting of figure building
plt.rcParams.update({'font.size': 7})


print("Code to generate the left side of Figure 1 from the texts")
n = 1000  # total number of points
points_per_cycle = 100  # number of points in one cycle
num_waves = 5  # number of parallel square waves
period = points_per_cycle  # Period of each wave
# Create the square waves
square_waves = np.zeros((num_waves, n))
for j in range(num_waves):
    for i in range(n):
        # Calculate the position in the cycle considering the offset
        # Shift each wave by a quarter of the period
        if (i // (points_per_cycle // 2) + j) % num_waves == 0:
            square_waves[j, i] = 1
# Create subplots
fig, axes = plt.subplots(num_waves, 1, figsize=(10, 8), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510] # Generate random vertical lines illustrating survey periods
# Plot each square wave in a separate subplot
for j in range(num_waves):
    axes[j].plot(square_waves[j], color='k', linewidth=0.5)
    axes[j].grid(alpha=0)
    # Draw vertical lines
    for x in vertical_lines_x:
        axes[j].axvline(x=x, color='red', linestyle='-')  # Red dashed line
## Calculating the probability of a survey picking an emitter at any point
# Background: Since there are "num_waves" emitters and from the plot above, one of them is in a failed state (y=1) at any point (x-axis)
print(f"The probability any emitter failing at any point is {1/num_waves}")
# Set common x-axis label
axes[4].set_xlabel('Time (Unit)', fontsize=15)
axes[2].set_ylabel('State', fontsize=15)
axes[0].set_title('Perfectly Ergodic System', fontsize=15)
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure1Left.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code to generate the right side of Figure 1 from the texts")
# When the system is sampled every unit of time
square_waves = np.zeros((num_waves, n)) # Create the square waves
for j in range(num_waves):
    for i in range(n):
        # Calculate the position in the cycle considering the offset
        # Shift each wave by a quarter of the period
        if (i // (points_per_cycle // 2) + j) % num_waves == 0:
            square_waves[j, i] = 1
# Create subplots
fig, axes = plt.subplots(1, figsize=(8, 5), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510]
# Plot each square wave in a separate subplot
for j in range(num_waves):
    axes.plot(square_waves[j], color='k', linewidth=0.5)
    axes.set_ylim(-0.5, 1.5)  # Set y-limits for clarity
    axes.grid(alpha=0)
# Draw vertical lines
for x in vertical_lines_x:
    axes.axvline(x=x, color='red', linestyle='-', label="Survey from left plot")  # Red dashed line
## Calculating the probability of failure after surveying the system of emitters every unit of the x-axis
# Since at any instant of the x-axis, for all emitters, only 1 emitter failed (y=1)
# After n units of the x-axis, the total number of times the system fails across all emitters will be equal to 1 x n = n
# Total number of observations across all emitters across n observations = n x num_waves
print(f"The mean probability of failure after surveying the system of {num_waves} emitters for every unit of {n} units of time is {(1*n)/(n*num_waves)}")
axes.axhline(np.sum(list(square_waves.sum(axis=0)))/(n * num_waves), color='b', linestyle='--', label=f"Mean = {(1*n*100)/(n*num_waves)}%")
# Set common x-axis label
axes.set_xlabel('Survey ID', fontsize=15)
axes.set_ylabel('State', fontsize=15)
axes.set_title('Results from Surveys at Every Possible Time', fontsize=15)
axes.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure1Right.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code to generate the left side of Figure 2 from the texts - still maintaining 20% on, 80% off")
# Create the square waves
square_waves = np.zeros((num_waves, n))
for j in range(num_waves):
    for i in range(n):
        # Calculate the position in the cycle considering the offset
        # Shift each wave by a quarter of the period
        if (i // (points_per_cycle // 2) + j) % num_waves == 0:
            square_waves[j, i] = 1
# Create subplots
fig, axes = plt.subplots(num_waves-1, 1, figsize=(10, 6), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510] # Generate random vertical lines illustrating survey periods
# Plot each square wave in a separate subplot
for j in range(num_waves-1):
    axes[j].plot(square_waves[j], color='k', linewidth=0.5)
    axes[j].grid(alpha=0)
    # Draw vertical lines
    for x in vertical_lines_x:
        axes[j].axvline(x=x, color='red', linestyle='-')  # Red dashed line
## Calculating the probability of a survey picking an emitter at any point
# Background: Since there are "num_waves" emitters and from the plot above, one of them is in a failed state (y=1) at any point (x-axis)
print(f"The probability any emitter failing at any point is {1/num_waves}")
# Set common x-axis label
axes[3].set_xlabel('Time (Unit)', fontsize=15)
axes[1].set_ylabel('State', fontsize=15)
axes[0].set_title('Individual Time Series', fontsize=15)
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure2Left.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code to generate the right side of Figure 2 from the texts - still maintaining 20% on, 80% off")
num_of_emitters = 4
# When the system is sampled every unit of time
square_waves = np.zeros((num_waves, n)) # Create the square waves
for j in range(num_waves):
    for i in range(n):
        # Calculate the position in the cycle considering the offset
        # Shift each wave by a quarter of the period
        if (i // (points_per_cycle // 2) + j) % num_waves == 0:
            square_waves[j, i] = 1
# Create subplots
fig, axes = plt.subplots(1, figsize=(8, 5), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510]
# Plot each square wave in a separate subplot
for j in range(num_waves-1):
    axes.plot(square_waves[j], color='k', linewidth=0.5)
    axes.set_ylim(-0.5, 1.5)  # Set y-limits for clarity
    axes.grid(alpha=0)
# Draw vertical lines
for x in vertical_lines_x:
    axes.axvline(x=x, color='red', linestyle='-', label="Survey from left plot")  # Red dashed line
## Calculating the probability of failure after surveying the system of emitters every unit of the x-axis
# Like Figure 1, each is still 20% on (y=1) and 80% off (y=0) all the time.
# 4 of 5 surveys of a population containing 4 emitters will produce 1/4 failed state and 1/5 will produce no emitter active (0%) - Not perfectly ergodic
EmissionsProfile_of_emitters = square_waves[:num_of_emitters]
Total_Nos_of_Failures = np.sum(list(EmissionsProfile_of_emitters.sum(axis=0)))
# Normalize the emissions profile and plot the result
normalized_emissions = EmissionsProfile_of_emitters.sum(axis=0) / num_of_emitters
axes.plot(range(n), normalized_emissions, color='green', linewidth=1, label="Observed count of emitters")
# After n units of the x-axis, the total number of times the system fails across all emitters will be equal to 1 x n = n
# Total number of observations across all emitters across n observations = n x num_waves
print(f"The mean probability of failure after surveying the system of {num_waves} emitters for every unit of {n} units of time is {(1*Total_Nos_of_Failures)/(n*num_of_emitters)}")
axes.axhline(Total_Nos_of_Failures/(n * num_of_emitters), color='b', linestyle='--', label=f"Mean = {(Total_Nos_of_Failures*100)/(n*num_of_emitters)}%")
# Set common x-axis label
axes.set_xlabel('Survey ID', fontsize=15)
axes.set_ylabel('State', fontsize=15)
axes.set_title('Results from Surveys at Every Possible Time', fontsize=15)
axes.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure2Right.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code to generate the left side of Figure 3 from the texts - still maintaining 20% on, 80% off")
randIntHolder = []  # Define holder for all the random offsets
high_duration = int(0.2 * points_per_cycle)  # 20% of the cycle is high (1)
low_duration = points_per_cycle - high_duration  # 80% of the cycle is low (0)

# Create the square waves
square_waves = np.zeros((num_waves, n))
# Function to check if a wave perfectly aligns with any previous wave
def check_alignment(new_wave, waves_so_far):
    for wave in waves_so_far:
        if np.array_equal(new_wave, wave):
            return True
    return False

# Store generated square waves for collision checking
generated_waves = []
# Generate square waves with random offsets, ensuring no perfect alignment
for j in range(num_waves):
    wave_generated = False
    while not wave_generated:
        random_offset = np.random.randint(0, points_per_cycle)  # Random offset for each wave
        randIntHolder.append(random_offset)
        temp_wave = np.zeros(n)
        for i in range(n):
            # Generate square wave with 2:8 ratio (20% high, 80% low)
            if (i + random_offset) % points_per_cycle < high_duration:
                temp_wave[i] = 1
        # Check if the wave perfectly aligns with any previous wave
        if not check_alignment(temp_wave, generated_waves):
            square_waves[j] = temp_wave
            generated_waves.append(temp_wave)
            wave_generated = True
# Create subplots
fig, axes = plt.subplots(num_waves, 1, figsize=(10, 8), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510] # Generate random vertical lines illustrating survey periods
# Plot each square wave in a separate subplot
for j in range(num_waves):
    axes[j].plot(square_waves[j], color='k', linewidth=0.5)
    axes[j].grid(alpha=0)
    # Draw vertical lines
    for x in vertical_lines_x:
        axes[j].axvline(x=x, color='red', linestyle='-')  # Red dashed line
# Set common x-axis label
axes[4].set_xlabel('Time (Unit)', fontsize=15)
axes[2].set_ylabel('State', fontsize=15)
axes[0].set_title('Individual Time Series', fontsize=15)
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure3Left.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code to generate the right side of Figure 3 from the texts - still maintaining 20% on, 80% off")
# Initialize variables
num_of_emitters = num_waves
square_waves = np.zeros((num_waves, n))  # Create the square waves
generated_waves = []  # Store generated square waves for collision checking

# Generate square waves with random offsets, ensuring no perfect alignment
for j in range(num_waves):
    wave_generated = False
    while not wave_generated:
        random_offset = randIntHolder[j]  # Random offset for each wave
        temp_wave = np.zeros(n)
        # Generate square wave with 2:8 ratio (20% high, 80% low)
        for i in range(n):
            if (i + random_offset) % points_per_cycle < high_duration:
                temp_wave[i] = 1
        # Check alignment to prevent perfect alignment with previous waves
        if not check_alignment(temp_wave, generated_waves):
            square_waves[j] = temp_wave
            generated_waves.append(temp_wave)
            wave_generated = True

# Create plot
fig, axes = plt.subplots(1, figsize=(8, 5), sharex=True)

# Plot each square wave
for j in range(num_waves):
    axes.plot(square_waves[j], color='k', linewidth=0.5)

# Ensure the y-limits are sufficient to avoid overlap between vertical lines and waves
axes.set_ylim(-0.5, 1.5)
axes.grid(False)  # Disable grid for clarity

# Draw vertical reference lines with a higher z-order so that they appear on top
for x in [510]:
    axes.axvline(x=x, color='red', linestyle='-', zorder=3, label="Survey from left plot")

# Calculate the failure statistics
EmissionsProfile_of_emitters = square_waves[:num_of_emitters]
Total_Nos_of_Failures = np.sum(EmissionsProfile_of_emitters.sum(axis=0))

# Normalize the emissions profile
normalized_emissions = EmissionsProfile_of_emitters.sum(axis=0) / num_of_emitters
axes.plot(normalized_emissions, color='green', linewidth=1, zorder=2, label="Observed count of emitters")

# Calculate the mean probability of failure
mean_failure_probability = Total_Nos_of_Failures / (n * num_of_emitters)
print(f"The mean probability of failure after surveying the system of {num_waves} emitters for {n} units of time is {mean_failure_probability}")

# Plot horizontal line for mean failure probability
axes.axhline(mean_failure_probability, color='b', linestyle='--', zorder=3, label=f"Mean = {mean_failure_probability * 100:.2f}%")

# Add labels, title, and legend
axes.set_xlabel('Survey ID', fontsize=15)
axes.set_ylabel('State', fontsize=15)
axes.set_title('Results from Surveys at Every Possible Time', fontsize=15)
axes.legend(loc="lower right")
# Finalize plot layout
fig.tight_layout()
# Save the figure
output_path = os.path.join(figureOutputFilePath, "Figure3Right.png")
plt.savefig(output_path, dpi=400)
plt.show()
# Close the figure
plt.close()

print("Code to generate the left side of Figure 4 from the texts - still maintaining 20% on, 80% off")
num_waves = 23  # number of parallel square waves
randIntHolder = []  # Define holder for all the random offsets
high_duration = int(0.2 * points_per_cycle)  # 20% of the cycle is high (1)
low_duration = points_per_cycle - high_duration  # 80% of the cycle is low (0)

# Create the square waves
square_waves = np.zeros((num_waves, n))
# Function to check if a wave perfectly aligns with any previous wave
def check_alignment(new_wave, waves_so_far):
    for wave in waves_so_far:
        if np.array_equal(new_wave, wave):
            return True
    return False

generated_waves = []

# Generate square waves with random offsets, ensuring no perfect alignment
for j in range(num_waves):
    while True:
        random_offset = np.random.randint(0, points_per_cycle)  # Random offset for each wave
        randIntHolder.append(random_offset)

        # Generate square wave with 2:8 ratio (20% high, 80% low)
        temp_wave = np.zeros(n)
        for i in range(n):
            if (i + random_offset) % points_per_cycle < high_duration:
                temp_wave[i] = 1

        # Check if the wave perfectly aligns with any previous wave
        if not check_alignment(temp_wave, generated_waves):
            square_waves[j] = temp_wave
            generated_waves.append(temp_wave)
            break  # Exit loop once the wave is generated without alignment

# Create subplots
fig, axes = plt.subplots(num_waves, 1, figsize=(10, 8), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510] # Generate random vertical lines illustrating survey periods
# Plot each square wave in a separate subplot
for j in range(num_waves):
    axes[j].plot(square_waves[j], color='k', linewidth=0.5)
    axes[j].grid(alpha=0)
    # Draw vertical lines
    for x in vertical_lines_x:
        axes[j].axvline(x=x, color='red', linestyle='-')  # Red dashed line
# Set common x-axis label
axes[-1].set_xlabel('Time (Unit)', fontsize=15)
axes[11].set_ylabel('State', fontsize=15)
axes[0].set_title('Individual Time Series', fontsize=15)
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure4Left.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()

# m = 5   # rows
# n = 1000 # columns
# df = np.zeros((m,n))
# for i in np.arange(0,m):
#     for j in np.arange(0,n):
#         if random.uniform(0,1)<0.2:
#             df[i,j] = 1
#         else :
#             df[i,j] = 0
#
# print(df.sum(axis=0).mean()/m)
# print(df.sum(axis=1).mean()/n)
#
# df_xx = []
# start = 5
# div = 5
# for i in np.arange(start,m+1,div):
#     df_xx.append(df[0:i,:].mean())
#
# fig, axs = plt.subplots(1, figsize=(8,5))
# axs.plot(np.arange(0,n),df.sum(axis=0)/m)
# axs.set_ylabel('Probablity', fontsize=15)
# axs.tick_params(axis='x', labelsize=10,rotation=30)
# # plt.legend(loc='upper right')
# plt.xlabel('Time')
# plt.title('5 random Emitters in an Ergodic System')
# axs.axhline(df.sum(axis=0).mean()/m, color='r')
# axs.set_ylim([-0.5,1])
# axs.set_xlim([0,n])


print("Code to generate the right side of Figure 4 from the texts - still maintaining 20% on, 80% off")
num_waves = 23  # number of parallel square waves
high_duration = int(0.2 * points_per_cycle)  # 20% of the cycle is high (1)
low_duration = points_per_cycle - high_duration  # 80% of the cycle is low (0)
# Create the square waves
square_waves = np.zeros((num_waves, n))
# Store generated square waves for collision checking
generated_waves = []
# Generate square waves with random offsets, ensuring no perfect alignment
for j in range(num_waves):
    random_offset = randIntHolder[j]  # Random offset for each wave
    temp_wave = np.zeros(n)
    for i in range(n):
        # Generate square wave with 2:8 ratio (20% high, 80% low)
        if (i + random_offset) % points_per_cycle < high_duration:
            temp_wave[i] = 1
        square_waves[j] = temp_wave

# Create subplots
fig, axes = plt.subplots(1, figsize=(8, 5), sharex=True)
# Specify x-values for vertical lines
vertical_lines_x = [510]
# Plot each square wave in a separate subplot
for j in range(num_waves):
    axes.plot(square_waves[j], color='k', linewidth=0.5)
    axes.set_ylim(-0.5, 1.5)  # Set y-limits for clarity
    axes.grid(alpha=0)
vertical_lines_x = [510]
# Draw vertical lines
for x in vertical_lines_x:
    axes.axvline(x=x, color='red', linestyle='-', label="Survey from left plot")  # Red dashed line
## Calculating the probability of failure after surveying the system of emitters every unit of the x-axis
# Like Figure 1, each is still 20% on (y=1) and 80% off (y=0) all the time.
EmissionsProfile_of_emitters = square_waves[:num_of_emitters]
Total_Nos_of_Failures = np.sum(list(EmissionsProfile_of_emitters.sum(axis=0)))
# Normalize the emissions profile
normalized_emissions = EmissionsProfile_of_emitters.sum(axis=0) / num_of_emitters
axes.plot(normalized_emissions, color='green', linewidth=1, zorder=2, label="Observed count of emitters")
# After n units of the x-axis, the total number of times the system fails across all emitters will be equal to 1 x n = n
# Total number of observations across all emitters across n observations = n x num_waves
print(f"The mean probability of failure after surveying the system of {num_waves} emitters for every unit of {n} units of time is {(1*Total_Nos_of_Failures)/(n*num_of_emitters)}")
axes.axhline(Total_Nos_of_Failures/(n * num_of_emitters), color='b', linestyle='--', label=f"Mean = {(Total_Nos_of_Failures*100)/(n*num_of_emitters)}%")
# Set common x-axis label
axes.set_xlabel('Survey ID', fontsize=15)
axes.set_ylabel('State', fontsize=15)
axes.set_title('Results from Surveys at Every Possible Time', fontsize=15)
axes.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure4Righta.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


m = 23   # rows
n = 1000 # columns
df = np.zeros((m,n))
for i in np.arange(0,m):
    for j in np.arange(0,n):
        if random.uniform(0,1)<0.2:
            df[i,j] = 1
        else :
            df[i,j] = 0

print(df.sum(axis=0).mean()/m)
print(df.sum(axis=1).mean()/n)
df_xx = []
start = 5
div = 5
for i in np.arange(start,m+1,div):
    df_xx.append(df[0:i,:].mean())
fig, axs = plt.subplots(1, figsize=(8,5))
axs.plot(np.arange(0,n),df.sum(axis=0)/m)
vertical_lines_x = [510]
# Draw vertical lines
for x in vertical_lines_x:
    axs.axvline(x=x, color='red', linestyle='-', label="Survey from left plot")  # Red dashed line
axs.set_ylabel('State', fontsize=15)
axs.tick_params(axis='x', labelsize=10, rotation=0)
# plt.legend(loc='upper right')
plt.xlabel('Survey ID', fontsize=15)
plt.title('Results from Surveys at Every Possible Time', fontsize=15)
axs.axhline(df.sum(axis=0).mean()/m, color='b', linestyle='--', label=f"Mean = {round(df.sum(axis=0).mean()*100/m, 2)}%")
axs.set_ylim([-0.5,1.5])
axs.set_xlim([0,n])
axs.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure4Rightb.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code for Part 2 of the assignment")
print("Code for generating the CDF plot")
hw2_data = pd.read_excel('C:\\Users\\chiem\\Documents\\SYS 580\\Coding Assignments\\Stats Assignment 2\\AvgFactors.xlsx', sheet_name='C PRV')
df_hw2 = hw2_data[[ 'BinStart', 'BinEnd', 'Count']]
df_hw2['cum_count'] = ''
temp = []
for i in np.arange(1,len(df_hw2)+1, 1):
    # print(df_hw2['Count'][0:i].sum())
    temp.append(df_hw2['Count'][0:i].sum())
df_hw2['cum_count'] = temp
df_hw2['cdf'] = temp/df_hw2['Count'].sum()
plt.plot(df_hw2['BinStart'], df_hw2['cum_count']/df_hw2['Count'].sum(), label="CDF Curve")
plt.xscale('log')
plt.ylim(0.75, 1.05)
plt.ylabel('Probability', fontsize=15)
plt.xlabel('Emission (scfh)', fontsize=15)
plt.title('CDF, Compressor PRV', fontsize=15)
plt.show()
# Close the figure
plt.close()


print("Code for plotting distribution of total methane emissions, Compressor PRV")
sum_mc_iter = []
for j in np.arange(0, 1000, 1):
    sum_emiss = []
    for i in np.arange(0, 600, 1):
        sum_emiss.append((random.uniform(0, 1)<hw2_data['prob'][0])*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']).values)
        # print((random.uniform(0,1)<0.2)*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']))
    # print(np.sum(sum_emiss))
    sum_mc_iter.append(np.sum(sum_emiss))
print(np.sum(sum_mc_iter))


fig, axs1 = plt.subplots(1, figsize=(8,5))
axs1.hist(sum_mc_iter, bins=30, color='skyblue', edgecolor='black', label="Emissions data")
#axs1.vlines(x = [np.percentile(sum_mc_iter,2.5),np.mean(sum_mc_iter),np.percentile(sum_mc_iter,97.5)], color = ['g','r','g'],ymin=0,ymax=np.histogram(sum_mc_iter, bins=30)[0].max()+5,ls='--')
#axs1.set_ylim(0, np.histogram(sum_mc_iter, bins=30)[0].max()+5)
# Calculate positions for the vertical lines
percentile_2_5 = np.percentile(sum_mc_iter, 2.5)
mean_val = np.mean(sum_mc_iter)
percentile_97_5 = np.percentile(sum_mc_iter, 97.5)
print(f"mean for 1000 simulation is {mean_val}[{percentile_2_5}, {percentile_97_5}]")
vline_positions = [percentile_2_5, mean_val, percentile_97_5]
# Create histogram for ymax value
hist_data, bins = np.histogram(sum_mc_iter, bins=30)
# Create figure and plot the histogram
axs1.hist(sum_mc_iter, bins=30, alpha=0.6, color='gray')
# Plot vertical lines with labels
colors = ['g', 'r', 'g']
labels = ['2.5 percentile', 'Mean', '97.5 percentile']
for i, (x, color, label) in enumerate(zip(vline_positions, colors, labels)):
    # Plot the vertical line
    axs1.vlines(x=x, ymin=0, ymax=hist_data.max() + 5, color=color, linestyle='--')
    # Add text label slightly above the line
    axs1.text(x, hist_data.max() + 2, label, color=color, ha='center', fontsize=10)
# axs1.set_xlabel('Bins')
axs1.set_ylabel('Count', fontsize=15)
axs1.set_xlabel('Emission (scfh)', fontsize=15)
axs1.set_title('Distribution of Total Methane Emissions, Compressor PRV (1000 MC runs)', fontsize=15)
axs1.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure5a.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


fig, axs = plt.subplots(1, figsize=(8,5))
axs.plot(np.arange(0,1000),sum_mc_iter, label="bootsrapped means")
axs.axhline(np.mean(sum_mc_iter),color='r',ls='--', label="mean emission")
axs.set_ylabel('Emission (scfh)', fontsize=15)
axs.set_xlabel('Count', fontsize=15)
axs.set_title('Distribution of Total Methane Emissions, Compressor PRV', fontsize=15)
axs.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure5b.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("Code for calculating how results change with number of MC iterations - 500 iterations")
sum_mc_iter_500 = []
for j in np.arange(0, 500, 1):
    sum_emiss = []
    for i in np.arange(0, 600, 1):
        sum_emiss.append((random.uniform(0, 1)<hw2_data['prob'][0])*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']).values)
        # print((random.uniform(0,1)<0.2)*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']))
    # print(np.sum(sum_emiss))
    sum_mc_iter_500.append(np.sum(sum_emiss))
print(np.sum(sum_mc_iter_500))


fig, axs1 = plt.subplots(1, figsize=(8,5))
axs1.hist(sum_mc_iter_500, bins=30, color='skyblue', edgecolor='black', label="Emissions data")
#axs1.vlines(x = [np.percentile(sum_mc_iter,2.5),np.mean(sum_mc_iter),np.percentile(sum_mc_iter,97.5)], color = ['g','r','g'],ymin=0,ymax=np.histogram(sum_mc_iter, bins=30)[0].max()+5,ls='--')
#axs1.set_ylim(0, np.histogram(sum_mc_iter, bins=30)[0].max()+5)
# Calculate positions for the vertical lines
percentile_2_5 = np.percentile(sum_mc_iter_500, 2.5)
mean_val = np.mean(sum_mc_iter_500)
percentile_97_5 = np.percentile(sum_mc_iter_500, 97.5)
print(f"mean for 500 simulation is {mean_val}[{percentile_2_5}, {percentile_97_5}]")
vline_positions = [percentile_2_5, mean_val, percentile_97_5]
# Create histogram for ymax value
hist_data, bins = np.histogram(sum_mc_iter_500, bins=30)
# Create figure and plot the histogram
axs1.hist(sum_mc_iter_500, bins=30, alpha=0.6, color='gray')
# Plot vertical lines with labels
colors = ['g', 'r', 'g']
labels = ['2.5 percentile', 'Mean', '97.5 percentile']
for i, (x, color, label) in enumerate(zip(vline_positions, colors, labels)):
    # Plot the vertical line
    axs1.vlines(x=x, ymin=0, ymax=hist_data.max() + 5, color=color, linestyle='--')
    # Add text label slightly above the line
    axs1.text(x, hist_data.max() + 2, label, color=color, ha='center', fontsize=10)
# axs1.set_xlabel('Bins')
axs1.set_ylabel('Count', fontsize=15)
axs1.set_xlabel('Emission (scfh)', fontsize=15)
axs1.set_title('Distribution of Total Methane Emissions, Compressor PRV(500 MC runs)', fontsize=15)
axs1.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure5c.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()

print("Code for calculating how results change with number of MC iterations - 250 iterations")
sum_mc_iter_250 = []
for j in np.arange(0, 250, 1):
    sum_emiss = []
    for i in np.arange(0, 600, 1):
        sum_emiss.append((random.uniform(0, 1)<hw2_data['prob'][0])*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']).values)
        # print((random.uniform(0,1)<0.2)*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']))
    # print(np.sum(sum_emiss))
    sum_mc_iter_250.append(np.sum(sum_emiss))
print(np.sum(sum_mc_iter_250))


fig, axs1 = plt.subplots(1, figsize=(8,5))
axs1.hist(sum_mc_iter_250, bins=30, color='skyblue', edgecolor='black', label="Emissions data")
#axs1.vlines(x = [np.percentile(sum_mc_iter,2.5),np.mean(sum_mc_iter),np.percentile(sum_mc_iter,97.5)], color = ['g','r','g'],ymin=0,ymax=np.histogram(sum_mc_iter, bins=30)[0].max()+5,ls='--')
#axs1.set_ylim(0, np.histogram(sum_mc_iter, bins=30)[0].max()+5)
# Calculate positions for the vertical lines
percentile_2_5 = np.percentile(sum_mc_iter_250, 2.5)
mean_val = np.mean(sum_mc_iter_250)
percentile_97_5 = np.percentile(sum_mc_iter_250, 97.5)
print(f"mean for 250 simulation is {mean_val}[{percentile_2_5}, {percentile_97_5}]")
vline_positions = [percentile_2_5, mean_val, percentile_97_5]
# Create histogram for ymax value
hist_data, bins = np.histogram(sum_mc_iter_250, bins=30)
# Create figure and plot the histogram
axs1.hist(sum_mc_iter_250, bins=30, alpha=0.6, color='gray')
# Plot vertical lines with labels
colors = ['g', 'r', 'g']
labels = ['2.5 percentile', 'Mean', '97.5 percentile']
for i, (x, color, label) in enumerate(zip(vline_positions, colors, labels)):
    # Plot the vertical line
    axs1.vlines(x=x, ymin=0, ymax=hist_data.max() + 5, color=color, linestyle='--')
    # Add text label slightly above the line
    axs1.text(x, hist_data.max() + 2, label, color=color, ha='center', fontsize=10)
# axs1.set_xlabel('Bins')
axs1.set_ylabel('Count', fontsize=15)
axs1.set_xlabel('Emission (scfh)', fontsize=15)
axs1.set_title('Distribution of Total Methane Emissions, Compressor PRV(250 MC runs)', fontsize=15)
axs1.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure5d.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()

print("Code for calculating how results change with number of MC iterations - 100 iterations")
sum_mc_iter_100 = []
for j in np.arange(0, 100, 1):
    sum_emiss = []
    for i in np.arange(0, 600, 1):
        sum_emiss.append((random.uniform(0, 1)<hw2_data['prob'][0])*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']).values)
        # print((random.uniform(0,1)<0.2)*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']))
    # print(np.sum(sum_emiss))
    sum_mc_iter_100.append(np.sum(sum_emiss))
print(np.sum(sum_mc_iter_100))


fig, axs1 = plt.subplots(1, figsize=(8,5))
axs1.hist(sum_mc_iter_100, bins=30, color='skyblue', edgecolor='black', label="Emissions data")
#axs1.vlines(x = [np.percentile(sum_mc_iter,2.5),np.mean(sum_mc_iter),np.percentile(sum_mc_iter,97.5)], color = ['g','r','g'],ymin=0,ymax=np.histogram(sum_mc_iter, bins=30)[0].max()+5,ls='--')
#axs1.set_ylim(0, np.histogram(sum_mc_iter, bins=30)[0].max()+5)
# Calculate positions for the vertical lines
percentile_2_5 = np.percentile(sum_mc_iter_100, 2.5)
mean_val = np.mean(sum_mc_iter_100)
percentile_97_5 = np.percentile(sum_mc_iter_100, 97.5)
print(f"mean for 100 simulation is {mean_val}[{percentile_2_5}, {percentile_97_5}]")
vline_positions = [percentile_2_5, mean_val, percentile_97_5]
# Create histogram for ymax value
hist_data, bins = np.histogram(sum_mc_iter_100, bins=30)
# Create figure and plot the histogram
axs1.hist(sum_mc_iter_100, bins=30, alpha=0.6, color='gray')
# Plot vertical lines with labels
colors = ['g', 'r', 'g']
labels = ['2.5 percentile', 'Mean', '97.5 percentile']
for i, (x, color, label) in enumerate(zip(vline_positions, colors, labels)):
    # Plot the vertical line
    axs1.vlines(x=x, ymin=0, ymax=hist_data.max() + 5, color=color, linestyle='--')
    # Add text label slightly above the line
    axs1.text(x, hist_data.max() + 2, label, color=color, ha='center', fontsize=10)
# axs1.set_xlabel('Bins')
axs1.set_ylabel('Count', fontsize=15)
axs1.set_xlabel('Emission (scfh)', fontsize=15)
axs1.set_title('Distribution of Total Methane Emissions, Compressor PRV(100 MC runs)', fontsize=15)
axs1.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure5e.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


print("When my number of locations varies between +/- 20% from the estimates you made previously")
sum_mc_iter_1 = []
for j in np.arange(0,1000,1):
    sum_emiss_1 = []
    for i in np.arange(0,random.choice(np.arange(480,720,1)),1):
        sum_emiss_1.append((random.uniform(0,1)<hw2_data['prob'][0])*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']))
        # print((random.uniform(0,1)<0.2)*(df_hw2.loc[df_hw2['cdf']==random.choice(df_hw2['cdf'])]['BinEnd']))
    # print(np.sum(sum_emiss_1))
    sum_mc_iter_1.append(np.sum(sum_emiss_1))
print(np.sum(sum_mc_iter_1))


fig, axs1 = plt.subplots(1, figsize=(8,5))
axs1.hist(sum_mc_iter_1, bins=30, color='skyblue', edgecolor='black', label="Emissions data")
#axs1.vlines(x = [np.percentile(sum_mc_iter,2.5),np.mean(sum_mc_iter),np.percentile(sum_mc_iter,97.5)], color = ['g','r','g'],ymin=0,ymax=np.histogram(sum_mc_iter, bins=30)[0].max()+5,ls='--')
#axs1.set_ylim(0, np.histogram(sum_mc_iter, bins=30)[0].max()+5)
# Calculate positions for the vertical lines
percentile_2_5 = np.percentile(sum_mc_iter_1, 2.5)
mean_val = np.mean(sum_mc_iter_1)
percentile_97_5 = np.percentile(sum_mc_iter_1, 97.5)
print(f"mean for 1000 simulation is {mean_val}[{percentile_2_5}, {percentile_97_5}]")
vline_positions = [percentile_2_5, mean_val, percentile_97_5]
# Create histogram for ymax value
hist_data, bins = np.histogram(sum_mc_iter_1, bins=30)
# Create figure and plot the histogram
axs1.hist(sum_mc_iter_1, bins=30, alpha=0.6, color='gray')
# Plot vertical lines with labels
colors = ['g', 'r', 'g']
labels = ['2.5 percentile', 'Mean', '97.5 percentile']
for i, (x, color, label) in enumerate(zip(vline_positions, colors, labels)):
    # Plot the vertical line
    axs1.vlines(x=x, ymin=0, ymax=hist_data.max() + 5, color=color, linestyle='--')
    # Add text label slightly above the line
    axs1.text(x, hist_data.max() + 2, label, color=color, ha='center', fontsize=10)
# axs1.set_xlabel('Bins')
axs1.set_ylabel('Count', fontsize=15)
axs1.set_xlabel('Emission (scfh)', fontsize=15)
axs1.set_title('Distribution of Total Methane Emissions, Compressor PRV (1000 MC runs)', fontsize=15)
axs1.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure6a.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()


fig, axs = plt.subplots(1, figsize=(8,5))
axs.plot(np.arange(0,1000),sum_mc_iter_1, label="MC runs")
axs.axhline(np.mean(sum_mc_iter_1),color='r',ls='--', label="mean emission")
axs.set_ylabel('Emission (scfh)', fontsize=15)
axs.set_xlabel('Count', fontsize=15)
axs.set_title('Distribution of Total Methane Emissions, Compressor PRV', fontsize=15)
axs.legend(loc="lower right")
fig.tight_layout()
path = os.path.join(figureOutputFilePath, "Figure6b.png")
plt.savefig(path, dpi=400)
plt.show()
# Close the figure
plt.close()

