import itertools
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
import numpy as np
import scipy.stats as stats
import os

print("Reading the measurement dataset.....")
# -----------------------------------------
# Reading the dataset for the assignment
# -----------------------------------------
# Specify the path to your Excel file
file_path = r"C:\Users\chiem\Documents\SYS 580\Coding Assignments\Stats Assignment 1\Input Data Set.xlsx"
figureOutputFilePath = "C:\\Users\\chiem\\Documents\\SYS 580\\Coding Assignments\\Stats Assignment 1\\code output"
# Read the Excel file
data = pd.read_excel(file_path)
# Global setting of figure building
plt.rcParams.update({'font.size': 7})


print("Extracting component level dataset....")
# ------------------------------------------------------------------------
# Extracting CH4 Emissions for RodPacking, HighBleed, and LongTail
# -----------------------------------------------------------------------
# Components of interest
components_of_interest = ['RodPacking', 'HighBleed', 'Connector']
# Initialize an empty dictionary for the output columns
output_data_component = {}
# Loop through each component and get the corresponding CH4 Emissions Rate (SCFM)
for component in components_of_interest:
    component_data = data[data['Component'] == component]
    # Add CH4 Emissions Rate (SCFM) column to the output
    output_data_component[f'CH4 Emissions Rate (SCFM)_{component}'] = pd.Series(component_data['CH4 Emissions Rate (SCFM)'].values)


print("Extracting subWCategory dataset....")
# ------------------------------------------------------------------------
# Extracting CH4 Emissions for Compressor and Pneumatics
# -----------------------------------------------------------------------
categories_of_interest = ['Compressor', 'Pneumatics']
# Initialize an empty dictionary for the output columns
output_data_category = {}
# Loop through each component and get the corresponding CH4 Emissions Rate (SCFM)
for category in categories_of_interest:
    category_data = data[data['SubWCategory'] == category]
    # Add CH4 Emissions Rate (SCFM) column to the output
    output_data_category[f'CH4 Emissions Rate (SCFM)_{category}'] = pd.Series(category_data['CH4 Emissions Rate (SCFM)'].values)
# Merge dataframe data (output_data_component, output_data_category)
FilteredData = pd.concat([pd.DataFrame(output_data_component), pd.DataFrame(output_data_category)], axis=1, ignore_index=False)


# Apply the function to shift cells up
def shift_cells_up(dataframe): # Function to shift cells up within each column
    for column in dataframe.columns:
        # Remove NaNs and reset the index for each column
        dataframe[column] = dataframe[column][dataframe[column].notna()].reset_index(drop=True)
    return dataframe
FilteredData = shift_cells_up(FilteredData)


print("Calculating primary statistics for each data...")
# Calculate the mean, median, and mode for each column
mean_values = FilteredData.mean()
median_values = FilteredData.median()
# Mode can return multiple values; here we are taking the first mode value for each column
mode_values = FilteredData.mode().iloc[0]
# Calculate variance and standard deviation
variance_values = FilteredData.var()
std_dev_values = FilteredData.std()
# Calculate Interquartile Range (IQR)
Q1 = FilteredData.quantile(0.25)
Q3 = FilteredData.quantile(0.75)
IQR_values = Q3 - Q1


print("Plot boxplot of measurement data")
# Create box plots for each column in a single figure
columnHeaders = list(itertools.chain.from_iterable([components_of_interest, categories_of_interest]))
columns = {}
for ch in columnHeaders:
    columns[f'CH4 Emissions Rate (SCFM)_{ch}'] = f'{ch}'
FilteredData=FilteredData.rename(columns=columns)
# Extract the specific names like "RodPacking," "Compressor," etc.
num_columns = len(FilteredData.columns)
fig1 = plt.figure(constrained_layout=False, figsize=(6.5, 7.0))
gs1 = fig1.add_gridspec(int(num_columns/2)+1, 2)
position = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)]
for i in list(range(len(FilteredData.columns))):
    f_ax = fig1.add_subplot(gs1[position[i]])
    boxdict = FilteredData.boxplot(column=[FilteredData.columns[i]], ax=f_ax, grid=False, showmeans=True, return_type='dict',
                                  meanline=True,
                                  boxprops=dict(linestyle='-', linewidth=0.6),
                                  flierprops={'marker': '+', 'markersize': 3})
    # Set title and Y-axis label using the short name
    f_ax.set_ylabel('Release Rate (scfm)')
    handles = [boxdict['medians'][0], boxdict['means'][0]]
    labels = ['median', 'mean']
    f_ax.legend(handles=handles, labels=labels)
fig1.tight_layout()
path = os.path.join(figureOutputFilePath, "boxplots.png")
plt.savefig(path, dpi=400)
plt.show()


print("Calculate PDF and CDF for each column")
fig2 = plt.figure(constrained_layout=False, figsize=(6.5, 7.0))
num_columns = len(FilteredData.columns)
gs2 = fig2.add_gridspec((num_columns // 2) + 1, 2)
position = [(i // 2, i % 2) for i in range(num_columns)]  # Dynamically calculate position for each plot
for i, column in enumerate(FilteredData.columns):
    ax = fig2.add_subplot(gs2[position[i]])
    # Filter values below the 99th percentile
    cdfpdf = FilteredData.loc[FilteredData[str(column)] < FilteredData[str(column)].quantile(0.99)]
    # Create bin edges with 0.25 increments
    bin_edges = np.arange(0, cdfpdf[str(column)].max() + 0.2, 0.2)
    # Compute PDF (histogram)
    counts, bins = np.histogram(cdfpdf[column], bins=bin_edges, density=False)
    # Normalize the histogram for PDF
    total_counts = counts.sum()
    pdf_values = counts / total_counts
    # Compute CDF from the PDF
    cdf_values = np.cumsum(pdf_values)
    # Plot PDF as bars
    ax.bar(x=bins[:-1], height=pdf_values, width=0.2, alpha=0.75, label='PDF', color='b', edgecolor='k', linewidth=0.8)
    # Plot CDF as a line
    ax.plot(bins[:-1], cdf_values, linestyle='-', color='r', label='CDF')
    # Annotate the column name
    ax.annotate(f"{column}", (0.03, 1.02), xycoords='axes fraction', ha='left', va='bottom', size=8)
    # Set labels
    ax.set_xlabel('Release Rate (scfm)', fontsize=7)
    ax.set_ylabel('Probability', fontsize=7)
    # Show the legend
    ax.legend(loc='lower right')
# Adjust layout to prevent overlapping elements
fig2.tight_layout()
# Save the figure to a file
path = os.path.join(figureOutputFilePath, "PDFandCDFs.png")
plt.savefig(path, dpi=400)
plt.show()


print("Get a 95% CI of the empirical distribution - use original distribution")
confidence_intervals = {}
for column in FilteredData.columns:
    # Drop NaN values
    data = FilteredData[column].dropna()
    # Calculate the 2.5th percentile and 97.5th percentile
    lower_bound = np.percentile(data, 2.5)
    upper_bound = np.percentile(data, 97.5)
    confidence_intervals[str(column)] = [lower_bound, upper_bound]
    print(f"95% CI for {column}: [{lower_bound:.4f}, {upper_bound:.4f}]")

print("Get a 95% CI of the empirical distribution - Simulated data")
def calculate_ci(data_sample, confidence_upper=97.5, confidence_lower=2.5):
    # Calculate the 2.5th percentile and 97.5th percentile
    lower_bound = np.percentile(data_sample, confidence_lower)
    upper_bound = np.percentile(data_sample, confidence_upper)
    return lower_bound, upper_bound
# Initialize the results dictionary to store CIs for each column
ci_results = {col: [] for col in FilteredData.columns}
# Loop over each column and calculate the original and computed CIs
for column in FilteredData.columns:
    original_data = FilteredData[column].dropna()  # Remove NaN values
    # Compute the confidence interval for the original distribution
    original_ci = calculate_ci(original_data)
    # Store the original CI in the results
    ci_results[column].append({'Sample Size': 'Original', 'CI': (original_ci[0], original_ci[1])})
    sample_sizes = list(range(100, len(FilteredData[column].dropna())*3, 100))
    # Loop over different sample sizes
    for S in sample_sizes:
        # Draw random samples of size S and compute their CIs
        sample = np.random.choice(original_data, size=S, replace=True)
        sample_ci = calculate_ci(sample)
        ci_results[column].append({'Sample Size': S, 'CI': (sample_ci[0], sample_ci[1])})
# Convert the results to a DataFrame for easier analysis
ci_df_list = []
for column, ci_info in ci_results.items():
    for result in ci_info:
        ci_df_list.append({'Column': column, 'Sample Size': result['Sample Size'], 'Lower CI': result['CI'][0], 'Upper CI': result['CI'][1]})
ci_df = pd.DataFrame(ci_df_list)
# Specify the path where the CSV will be saved
csv_file_path = os.path.join(figureOutputFilePath, "ci_results.csv")
# Save the DataFrame to a CSV file
ci_df.to_csv(csv_file_path, index=False)

print("Get bootstrapped mean of the data...")
# Function to compute the bootstrapped mean and confidence interval
def bootstrapMean_ci(data_column, n_bootstrap=1000, confidence=0.95):
    bootstrapped_means = []
    for _ in range(n_bootstrap):
        # Generate a bootstrap sample with replacement
        bootstrap_sample = np.random.choice(data_column, size=len(data_column), replace=True)
        # Compute the mean of the bootstrap sample
        bootstrapped_means.append(np.mean(bootstrap_sample))
    # Compute the confidence interval
    lower_bound = np.percentile(bootstrapped_means, (1 - confidence)/2 * 100)
    upper_bound = np.percentile(bootstrapped_means, (1 + confidence)/2 * 100)
    return np.mean(bootstrapped_means), lower_bound, upper_bound, bootstrapped_means

# Initialize a list to store the results
fig3 = plt.figure(constrained_layout=False, figsize=(6.5, 7.0))
num_columns = len(FilteredData.columns)
gs3 = fig3.add_gridspec((num_columns // 2) + 1, 2)
position = [(i // 2, i % 2) for i in range(num_columns)]  # Dynamically calculate position for each plot
bootstrap_results = []
# Loop over each column and calculate the bootstrapped mean and CI
for j, column in enumerate(FilteredData.columns):
    column_data = FilteredData[column].dropna()  # Remove NaN values
    mean, lower_ci, upper_ci, bootstrapped_means = bootstrapMean_ci(column_data, n_bootstrap=1000, confidence=0.95)
    # Append the results for each column
    bootstrap_results.append({
        'Column': column,
        'Original Mean': np.mean(column_data),
        'Bootstrapped Mean': mean,
        '95% Lower CI': lower_ci,
        '95% Upper CI': upper_ci})
    # Plot the distribution of the mean
    fax = fig3.add_subplot(gs3[position[j]])
    # Create bin edges with 0.25 increments
    bin_edges = np.arange(0, np.max(bootstrapped_means) + 0.015, 0.015)
    # Compute PDF (histogram)
    counts, bins = np.histogram(bootstrapped_means, bins=bin_edges, density=False)
    # Normalize the histogram for PDF
    total_counts = counts.sum()
    pdf_values = counts / total_counts
    # Compute CDF from the PDF
    cdf_values = np.cumsum(pdf_values)
    # Plot PDF as bars
    fax.bar(x=bins[:-1], height=pdf_values, width=0.015, alpha=0.75, label='PDF', color='b', edgecolor='k', linewidth=0.8)
    # Plot CDF as a line
    fax.plot(bins[:-1], cdf_values, linestyle='-', color='r', label='CDF')
    fax.plot([mean, mean], [0, 1.0], ls=':', lw=1.5, c='darkorange', marker='None', label="Bootstrapped Mean")  # vertical line
    fax.plot([np.mean(column_data), np.mean(column_data)], [0, 1.0], ls=':', lw=1.5, c='k', marker='None', label="Actual Mean")  # vertical line
    fax.plot([upper_ci, upper_ci], [0, 0.975], ls=':', lw=1.5, c='forestgreen', marker='None', label="95% CI")  # vertical line
    fax.plot([lower_ci, lower_ci], [0, 0.025], ls=':', lw=1.5, c='forestgreen', marker='None')  # vertical line
    fax.plot([0, upper_ci], [0.975, 0.975], ls=':', lw=1.5, c='forestgreen', marker='None')  # horizontal line
    fax.plot([0, lower_ci], [0.025, 0.025], ls=':', lw=1.5, c='forestgreen', marker='None')  # horizontal line
    # Annotate the column name
    fax.annotate(f"{column}", (0.03, 1.02), xycoords='axes fraction', ha='left', va='bottom', size=8)
    # Set labels
    fax.set_xlabel('Mean Release Rate (scfm)', fontsize=7)
    fax.set_ylabel('Probability', fontsize=7)
    # Show the legend
    fax.legend(loc='upper left')
    fax.set_xlim(np.percentile(bootstrapped_means, 0), np.percentile(bootstrapped_means, 99))
# Convert the results to a DataFrame for easier analysis
bootstrap_df = pd.DataFrame(bootstrap_results)
# Save the results to a CSV file (change the path to your desired location)
bootstrap_df.to_csv(os.path.join(figureOutputFilePath, "bootstrapped_mean_ci_results.csv"), index=False)
# Adjust layout to prevent overlapping elements
fig3.tight_layout()
# Save the figure to a file
path = os.path.join(figureOutputFilePath, "means.png")
plt.savefig(path, dpi=400)
plt.show()

print("Bias-corrected bootstrap method")
def calculate_bca_bootstrap(data, n_bootstrap=1000, alpha=0.05):
    # Calculate the mean of each bootstrap samples
    bootstrapped_stats = np.array([np.mean(np.random.choice(data, size=len(data), replace=True)) for _ in range(n_bootstrap)])
    # Bias-correction calculation (z0)
    prop_smaller = np.sum(bootstrapped_stats < np.mean(data)) / bootstrapped_stats.size
    z0 = stats.norm.ppf(prop_smaller) # inverse of ppf
    # Calculate the acceleration factor (a)
    jackknife_stats = np.array([stats.skew(np.delete(list(data), i)) for i in range(len(data))])  # calculating the mean of each jackknife resampling
    stat_mean = np.mean(jackknife_stats)
    a = np.sum((stat_mean - jackknife_stats) ** 3) / (6 * np.sum((stat_mean - jackknife_stats) ** 2) ** 1.5)
    # Calculate bias-corrected bootstrap mean (μ_BC)
    n = len(data)
    theta = 2 * np.sum((1 / (1 - (bootstrapped_stats - np.mean(data)) / (n - 1))) ** 2) / (n - 1)
    mu_BC = np.mean(data) + theta * (np.mean(data) - np.mean(bootstrapped_stats))
    # Compute the percentiles for the confidence intervals
    z_alpha_low = stats.norm.ppf(alpha / 2)
    z_alpha_high = stats.norm.ppf(1 - alpha / 2)
    # Adjusted confidence interval percentiles using bias-correction and acceleration
    pct_low = stats.norm.cdf(z0 + (z0 + z_alpha_low) / (1 - a * (z0 + z_alpha_low)))
    pct_high = stats.norm.cdf(z0 + (z0 + z_alpha_high) / (1 - a * (z0 + z_alpha_high)))
    # Determine the bootstrap percentiles corresponding to the adjusted percentiles
    lower_bound = np.percentile(bootstrapped_stats, 100 * pct_low)
    upper_bound = np.percentile(bootstrapped_stats, 100 * pct_high)
    return lower_bound, upper_bound, bootstrapped_stats, mu_BC

# Initialize a list to store the results
fig4 = plt.figure(constrained_layout=False, figsize=(6.5, 7.0))
num_columns = len(FilteredData.columns)
gs4 = fig4.add_gridspec((num_columns // 2) + 1, 2)
position = [(i // 2, i % 2) for i in range(num_columns)]  # Dynamically calculate position for each plot
bootstrap_results = []
# Loop over each column and calculate the bootstrapped mean and CI
for j, column in enumerate(FilteredData.columns):
    column_data = FilteredData[column].dropna()  # Remove NaN values
    lower_ci_bca, upper_ci_bca, bootstrapped_means, mu_BC = calculate_bca_bootstrap(column_data)
    _, lower_ci, upper_ci, _ = bootstrapMean_ci(column_data, n_bootstrap=1000, confidence=0.95)
    # Show the bias-corrected mean
    #bias_corrected_mean = (2 * np.mean(column_data)) - np.mean(bootstrapped_means)
    print(f"The bias corrected mean for column{column} is {mu_BC}")
    # Plot the distribution of the mean
    axes = fig4.add_subplot(gs4[position[j]])
    # Create bin edges with 0.25 increments
    bin_edges = np.arange(0, np.max(bootstrapped_means) + 0.015, 0.015)
    # Compute PDF (histogram)
    counts, bins = np.histogram(bootstrapped_means, bins=bin_edges, density=False)
    # Normalize the histogram for PDF
    total_counts = counts.sum()
    pdf_values = counts / total_counts
    # Compute CDF from the PDF
    cdf_values = np.cumsum(pdf_values)
    # Plot PDF as bars
    axes.bar(x=bins[:-1], height=pdf_values, width=0.015, alpha=0.75, label='PDF', color='b', edgecolor='k', linewidth=0.8)
    # Plot CDF as a line
    axes.plot(bins[:-1], cdf_values, linestyle='-', color='r', label='CDF')
    axes.plot([upper_ci, upper_ci], [0, 1.0], ls=':', lw=1.5, c='forestgreen', marker='None', label="95% CI Interval")  # vertical line
    axes.plot([lower_ci, lower_ci], [0, 1.0], ls=':', lw=1.5, c='forestgreen', marker='None')  # vertical line
    axes.plot([upper_ci_bca, upper_ci_bca], [0, 1.0], ls=':', lw=1.5, c='darkorange', marker='None', label="BCa Interval")  # vertical line
    axes.plot([lower_ci_bca, lower_ci_bca], [0, 1.0], ls=':', lw=1.5, c='darkorange', marker='None')  # vertical line
    # Annotate the column name
    axes.annotate(f"{column}", (0.03, 1.02), xycoords='axes fraction', ha='left', va='bottom', size=8)
    # Set labels
    axes.set_xlabel('Mean Release Rate (scfm)', fontsize=7)
    axes.set_ylabel('Probability', fontsize=7)
    # Show the legend
    axes.legend(loc='upper left')
    axes.set_xlim(np.percentile(bootstrapped_means, 0), np.percentile(bootstrapped_means, 99.7))
# Adjust layout to prevent overlapping elements
fig4.tight_layout()
# Save the figure to a file
path = os.path.join(figureOutputFilePath, "meansBca.png")
plt.savefig(path, dpi=400)
plt.show()
