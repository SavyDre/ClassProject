import itertools
import pandas as pd
import pathlib
import math as M
from scipy.integrate import cumtrapz
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.stats import norm
import numpy as np
from scipy.stats import binom
import scipy.stats as stats
import os
from datetime import datetime, timedelta

def extractDZ_Calc(sheet_name, usecols, skiprow, nRows, filepath_to_studysheets, Dict_NewColsWithVals, Dict_Prefix):
    """
    Extracts data from a specified Excel sheet, renames columns based on given rules,
    and adds additional columns with specified values.

    Parameter
        - sheet_name: str, Name of the Excel sheet to read from
        - usecols: str, Columns to extract from the sheet (e.g., 'B:P')
        - skiprow: int, Number of rows to skip before the header row
        - nRows: int, Number of rows to read
        - filepath_to_studysheets: str, Path to the Excel file
        - Dict_NewColsWithVals: dict, Dictionary with new column names as keys and their default values as values
        - Dict_Prefix: dict, Dictionary with prefixes as keys and tuples indicating the column index range as values
    return
        DataFrame with extracted and modified data
    """

    # Load the specified rows and columns from the Excel sheet
    df = pd.read_excel(filepath_to_studysheets, sheet_name=sheet_name, skiprows=skiprow, usecols=usecols, nrows=nRows)

    # Initialize a list to store the new column names
    new_columns = []

    # Iterate over each column in the DataFrame and rename based on Dict_Prefix rules
    for i, col in enumerate(df.columns):
        renamed = False  # Track if the column has been renamed
        for prefix, (start_idx, end_idx) in Dict_Prefix.items():
            # Check if the column index falls within the specified range
            if start_idx <= i <= end_idx:
                new_columns.append(prefix + col.split('.')[0])  # Remove any suffixes from column names if present
                renamed = True
                break
        # If no renaming rule was applied, keep the original column name
        if not renamed:
            new_columns.append(col.split('.')[0])

    # Update DataFrame columns with the new names
    df.columns = new_columns

    # Add additional columns with specified default values
    for col_name, default_value in Dict_NewColsWithVals.items():
        df[col_name] = default_value

    return df

class Markov:
    def __init__(self, t_matrix=None, t_state_names=None):
        """Initialize the Markov object with an optional transition matrix and state names."""
        self.t_name = None  # Optional name for the transition matrix or process
        self.t_matrix = t_matrix if t_matrix is not None else np.array([])  # Transition matrix, defaults to empty array
        self.t_state_names = t_state_names if t_state_names is not None else []  # List of state names, defaults to empty list
        self.t_state_numbers = []  # Placeholder for state numbers (e.g., indices)
        self.v_state_time = None  # Placeholder for time spent in each state

    @property
    def t_time_in_state(self):
        """Calculate the average time spent in each state based on `v_state_time`."""
        if self.v_state_time is None:
            return np.array([])  # Return empty array if no timing data is available
        return np.array([np.mean(time) for time in self.v_state_time])  # Average time per state

    @property
    def t_matrix(self):
        """Getter for the transition matrix."""
        return self._t_matrix

    @t_matrix.setter
    def t_matrix(self, matrix):
        """Setter for the transition matrix with validation and normalization."""
        if matrix is None:
            self._t_matrix = np.array([])  # Set as empty array if matrix is None
        elif isinstance(matrix, np.ndarray):
            if matrix.shape[0] != matrix.shape[1]:  # Ensure square matrix
                raise ValueError("Transition matrix must be square")
            row_sums = matrix.sum(axis=1)
            if not np.allclose(row_sums, 1):  # Normalize if rows do not sum to 1
                print("Normalizing transition matrix rows to sum to 1")
                matrix = matrix / row_sums[:, None]  # Normalize rows
            self._t_matrix = matrix  # Assign the validated matrix
        else:
            raise TypeError("Transition matrix must be a numpy array")

    def stable(self, tolerance=1e-8, debug=False):
        """Calculate the stable distribution by finding the eigenvector for eigenvalue 1."""
        if self._t_matrix.size == 0:
            return np.array([])  # Return empty array if no matrix is set
        eigenvalues, eigenvectors = np.linalg.eig(self._t_matrix.T)  # Eigen decomposition
        idx = np.isclose(eigenvalues, 1, atol=tolerance)  # Find eigenvalues close to 1
        stable_dist = np.real(eigenvectors[:, idx].flatten())  # Extract corresponding eigenvector
        stable_dist /= stable_dist.sum()  # Normalize to make a probability distribution
        return stable_dist

    def next_state(self, start_state, N=1):
        """Generate a sequence of next states from the starting state."""
        if self._t_matrix.size == 0:
            return []  # Return empty if no transition matrix is set
        cdf_matrix = np.cumsum(self._t_matrix, axis=1)  # Cumulative distribution for transition
        current_state = start_state
        states = [start_state]
        for _ in range(N):
            rand_val = np.random.rand()  # Random value for transition
            next_state = np.searchsorted(cdf_matrix[current_state], rand_val)  # Find next state
            states.append(next_state)
            current_state = next_state  # Update current state
        return states

    def gen_time_series(self, start_state, Nsteps, offset_state=0, start_time=None, round_times=False):
        """Generate a time series of states with durations based on transition probabilities."""
        if self.v_state_time is None:
            raise ValueError("State timing must be set to generate time series")
        state_list = self.next_state(start_state, Nsteps)  # Sequence of states
        time_series = []
        time = 0  # Initialize time counter

        for state in state_list:
            if self.v_state_time is None:
                delta_t = np.random.choice(self.t_time_in_state)  # Random duration if timing data is missing
            else:
                delta_t = np.mean(self.v_state_time[state])  # Average duration in state
            if round_times:
                delta_t = round(delta_t)  # Optionally round the time
            time_series.append((time, time + delta_t, state + offset_state))  # Add time interval and state
            time += delta_t  # Increment time
        return time_series

    def as_table(self):
        """Convert the transition matrix and properties to a table (DataFrame)."""
        import pandas as pd
        if not self._t_matrix.size:
            return pd.DataFrame()  # Return empty DataFrame if no matrix
        return pd.DataFrame(self._t_matrix, columns=self.t_state_names, index=self.t_state_names)  # DataFrame with state names as labels


print("Reading datasets.....")
# Reading the dataset for the assignment
plt.rcParams.update({'font.size': 7}) # Global setting of figure building

# Specify root to data directory
rootpath = "C:\\Users\\chiem\\Documents\\SYS 580\\Coding Assignments"
figureOutputFilePath = pathlib.PurePath(rootpath, "Code Output")
# Specify path to study sheet
filepath_to_studysheets = pathlib.PurePath(rootpath, "Final Project\\Data\\Inventory Data\\P6_3stages_gaslift_DZ_Comments.xlsx")
ContinuousWellsDF = pd.read_excel(filepath_to_studysheets, sheet_name="Continous Wells")
ContinuousSeparatorsDF = pd.read_excel(filepath_to_studysheets, sheet_name="Continuous Separators")
TankBatteryDF = pd.read_excel(filepath_to_studysheets, sheet_name="Tank Battery")
FlaresDF = pd.read_excel(filepath_to_studysheets, sheet_name="Flares")
VRUsDF = pd.read_excel(filepath_to_studysheets, sheet_name="VRUs")
GasLiftDF = pd.read_excel(filepath_to_studysheets, sheet_name="Gas Lift")
OtherDF = pd.read_excel(filepath_to_studysheets, sheet_name="Other")
FFLinksDF = pd.read_excel(filepath_to_studysheets, sheet_name="FFLinks")
DZGasCalcsDF = pd.read_excel(filepath_to_studysheets, sheet_name="DZ Gas Calcs")

# Specify path to Factors
filepath_to_factors = pathlib.PurePath(rootpath, "Final Project\\Data\\Inventory Data\\Factors.csv")
FactorsDF = pd.read_csv(filepath_to_factors)

# Specify and read paths for gas flashed/produced from condensates/oil at condensate tank, stage 1, 2, and 3 of seperation
Dict_Prefix_cond = {"whole_gas_produced_": (3, 6), "Methane_gas_produced_": (7, 10), "Ethane_gas_produced_": (11, 14)}
Dict_NewColsWithVals_cond = {"Fluid Type": "Condensates", "Whole_gas_unit": "scf/day", "Methane_gas_unit": "Kg/day",
                             "Ethane_gas_unit": "Kg/day"}
producedGasDF_cond = extractDZ_Calc(sheet_name="DZ Gas Calcs", usecols="B:P", skiprow=4, nRows=24,
                                    filepath_to_studysheets=filepath_to_studysheets,
                                    Dict_NewColsWithVals=Dict_NewColsWithVals_cond,
                                    Dict_Prefix=Dict_Prefix_cond)

# Specify and read paths for gas flashed/produced from produced water at stage 1 and 2 of seperation
Dict_Prefix_wat = {"whole_gas_produced_": (3, 4), "Methane_gas_produced_": (5, 6), "Ethane_gas_produced_": (7, 8)}
Dict_NewColsWithVals_wat = {"Fluid Type": "Water", "Whole_gas_unit": "scf/day", "Methane_gas_unit": "Kg/day",
                            "Ethane_gas_unit": "Kg/day"}
producedGasDF_wat = extractDZ_Calc(sheet_name="DZ Gas Calcs", usecols="B:D,Q:V", skiprow=4, nRows=24,
                                    filepath_to_studysheets=filepath_to_studysheets,
                                    Dict_NewColsWithVals=Dict_NewColsWithVals_wat,
                                    Dict_Prefix=Dict_Prefix_wat)

# Read Measurement data
filepath_to_studysheets = pathlib.PurePath(rootpath, "Final Project\\Data\\Measurement Data\\measurement_data_v6_corrected.xlsx")
Aerial_DF = pd.read_excel(filepath_to_studysheets, sheet_name="Aerial equipment")
OGI_DF = pd.read_excel(filepath_to_studysheets, sheet_name="OGI")
Flux_DF = pd.read_excel(filepath_to_studysheets, sheet_name="Flux")

# Initialize simulation parameters
mc = 1000 # Number of Monte Carlo simulations
overallDuration = 365 # Total duration in days over which emissions should be evaluated
nos_VRTs = 2 # The number of VRTs
AnnualTimeConversionDict = {"s": 86400, "min": 1440, "d": 1, "wk": 1/7, "y": 1/365} # conversion of time units in terms of days
# TODO: Could try making this data extraction automatic. Gas composition of methane in kg per scf of whole gas
GC_Dict = {"Default-LeakGc": 0.0136195339789355, "Well-Condensate.Stage1-Flash": 0.0136884425333462,
           "Well-Condensate.Stage1-Condensate.Stage2-Flash": 0.0120450610698665,
           "Well-Condensate.Stage1-Condensate.Stage2-Condensate.Stage3-Flash": 0.0044702091573043,
           "Well-Water.Stage1-Water.Stage2-Water.Tank-Flash": 0.0120719558847198,
           "Well-Condensate.Stage1-Condensate.Stage2-Condensate.Stage3-Condensate.Tank-Flash": 0.0005522861725368,
           "Well-Water.Stage1-Water.Tank-Flash": 0.0143520392160257}

def selectfiletype(dataFilePath, opExt):
    """
    Parameters
        - dataFilePath: Path to file directory
        - opExt: The file extension (e.g., .csv, .xlsx, etc)
    return:
        The dataframe of the file
    """
    if opExt == '.xlsx':
        opDF = pd.read_excel(dataFilePath, engine='openpyxl')
    elif opExt == '.csv':
        opDF = pd.read_csv(dataFilePath)
    elif opExt == '.xls':
        opDF = pd.read_excel(dataFilePath, engine='xlrd')
    else:
        raise Exception(f'Unable to parse file, unhandled extension: {opExt}')
    return opDF

def timestamp2datetime(timestamp, year=2023, month=1, day=1):
    """
    Convert a timestamp (in seconds) to a datetime object relative to a given reference date.

    Parameters:
        - timestamp (int/float): The time in seconds to convert.
        - year (int): The reference year for the start date (default is 2023).
        - month (int): The reference month for the start date (default is January).
        - day (int): The reference day for the start date (default is 1st).

    Returns:
        - datetime: A datetime object representing the exact time.
    """
    # Create a datetime object for the reference start date
    reference_date = datetime(year, month, day)

    # Add the timestamp (in seconds) to the reference date
    actual_time = reference_date + timedelta(seconds=timestamp)

    return actual_time

def locationCountUncertainty(s, pLeak, mc=1000, confidence=0.95):
    # Generate a s x mc matrix of random numbers between 0 and 1
    x = np.random.rand(s, mc)
    Y = np.sum(x <= pLeak, axis=0) # Sum along each column
    lower_bound = np.percentile(Y, (1 - confidence)/2 * 100)
    upper_bound = np.percentile(Y, (1 + confidence)/2 * 100)

    # Probability of exactly x successes given s attempts, each of which has a
    # probability of success of pLeak
    return Y, lower_bound, upper_bound

def locationCountUsingBinomialDist(S, pLeak, confidence=0.95):
    """
    Probability of exactly x successes given s attempts, each of which has a probability of success of pLeak
    Parameter
        - S: number of samples or attempts
        - pLeak: Probability of success in each trial
        - confidence: confidence interval/uncertainty
    return
    """
    # Generate possible number of successes (0 to S)
    possibleNosOfSucesses = np.arange(0, S + 1) # integers
    # Calculate the probability of exactly each s number of success in possibleNosOfSucesses
    probabilities = binom.pmf(possibleNosOfSucesses, S, pLeak)
    # Calculate the uncertainty on the calculated probabilities
    lower_bound = np.percentile(probabilities, (1 - confidence) / 2 * 100)
    upper_bound = np.percentile(probabilities, (1 + confidence) / 2 * 100)
    # Find elements in the calculated probabilities closest to the calculated percentiles
    closest_to_lower = min(probabilities, key=lambda x: abs(x - lower_bound))
    closest_to_upper = min(probabilities, key=lambda x: abs(x - upper_bound))
    # Find corresponding elements in possibleNosOfSucesses based on the index of the closest values in probabilities
    count_lowerBound = possibleNosOfSucesses[list(probabilities).index(closest_to_lower)]
    count_upperBound = possibleNosOfSucesses[list(probabilities).index(closest_to_upper)]
    return count_lowerBound, count_upperBound

def locationCountUsingBinomialDist_MC(S, pLeak, mc=1000, confidence=0.95):
    """
    Probability of exactly x successes given s attempts, each of which has a probability of success of pLeak
    Parameter
        - S: number of samples or attempts
        - mc: number of monte carlo simulation
        - pLeak: Probability of success in each trial
        - confidence: confidence interval/uncertainty
    return:
    """
    # Generate possible number of successes (0 to S)
    possibleNosOfSucesses = np.arange(0, S + 1)  # integers
    # Monte Carlo simulation: Perform mc trials and record number of successes in each MC simulation
    simulated_successes = np.random.binomial(S, pLeak, mc) # Each entry is the result of a single binomial experiment with parameters S and pLeak
    # Calculate the frequency of each number of successes
    success_probabilities = np.bincount(simulated_successes, minlength=S + 1)/mc
    # Calculate the uncertainty on the calculated probabilities
    lower_bound = np.percentile(success_probabilities, (1 - confidence) / 2 * 100)
    upper_bound = np.percentile(success_probabilities, (1 + confidence) / 2 * 100)
    # Find elements in the calculated probabilities closest to the calculated percentiles
    closest_to_lower = min(success_probabilities, key=lambda x: abs(x - lower_bound))
    closest_to_upper = min(success_probabilities, key=lambda x: abs(x - upper_bound))
    # Find corresponding elements in possibleNosOfSucesses based on the index of the closest values in probabilities
    count_lowerBound = possibleNosOfSucesses[list(success_probabilities).index(closest_to_lower)]
    count_upperBound = possibleNosOfSucesses[list(success_probabilities).index(closest_to_upper)]
    return count_lowerBound, count_upperBound

def samplingEmissionFactors(DF, emissionFactors, probability, mc, Nc):
    """
    Sample emission factors based on provided probabilities.
        - emissionFactors: column header for emission factors
        - probability: column header for probabilities (frequency/total)
        - mc: Number of Monte Carlo Simulation
        - Nc: Number of samples
        - DF: Dataframe of emission factors
    return:
        - Array of sampled emission factors with shape (Nc, mc)
    """

    DF["CDF"] = DF[str(probability)].cumsum()
    # Create the interpolation function
    interpolator = interp1d(DF["CDF"].tolist(), DF[str(emissionFactors)].tolist(), kind='linear', fill_value="extrapolate")
    # Generate random values for sampling
    rand_values = np.random.rand(Nc, mc)  # Shape (Nc, mc)
    # Return sampled emission factors with shape (Nc, mc)
    sampledEmissionFactors = interpolator(rand_values)
    # Restrict to non-negative values by applying a lower bound of 0
    sampledEmissionFactors = np.maximum(sampledEmissionFactors, 0)

    return sampledEmissionFactors


def TotalEmissionsPerSurveyUsingPLeak(DF, mc, Nc, pLeak, emissionFactors, probability, confidence=0.95):
    """
    Calculate the total emissions per survey given a probability of leaks and emission factors.

    Parameter
        - DF: Dataframe of emission factors
        - mc: int, Number of Monte Carlo simulations
        - Nc: int, Number of components in each survey
        - pLeak: float, Probability of each component having a leak
        - emissionFactors: column header for emission factors
        - probability: column header for probabilities (frequency/total)
        - confidence: float, Confidence level for interval (default is 0.95)
    return
        - mean, lower_bound, upper_bound of total emissions
    """
    # Make sure each column is a float
    DF[str(emissionFactors)] = DF[str(emissionFactors)].apply(lambda e: float(e))
    DF[str(probability)] = DF[str(probability)].apply(lambda p: float(p))
    # Generate a (Nc, mc) matrix of random leak detections based on pLeak
    DetectOrNot = np.random.rand(Nc, mc) <= pLeak
    # sample emission factors of shape (Nc, mc)
    sampledEmissionFactors = samplingEmissionFactors(DF=DF, emissionFactors=emissionFactors, probability=probability, mc=mc, Nc=Nc)
    # Calculate total emissions for each simulation
    Totalemissions = np.sum(DetectOrNot * sampledEmissionFactors, axis=0)
    # Calculate mean and confidence interval
    mean = np.mean(Totalemissions)
    lower_bound = np.percentile(Totalemissions, (1 - confidence) / 2 * 100)
    upper_bound = np.percentile(Totalemissions, (1 + confidence) / 2 * 100)

    return Totalemissions, mean, lower_bound, upper_bound


def TotalEmissions4StuckDumpValve(DF, mc, Nc, fraction, probability, totalFlashGas):
    """
    Calculate the total emissions from a stuck dump valve by sampling flash gas fractions.

    Parameter
        - DF: DataFrame containing columns for fraction and probability
        - mc: int, number of Monte Carlo simulations
        - Nc: int, number of components in each simulation
        - fraction: str, column name representing fraction of flash gas
        - probability: str, column name representing cumulative probabilities
        - totalFlashGas: float, total flash gas amount
    return:
        - array of total emissions for each Monte Carlo sample
    """
    # Make sure each column is a float
    DF[str(fraction)] = DF[str(fraction)].apply(lambda e: float(e))
    DF[str(probability)] = DF[str(probability)].apply(lambda p: float(p))

    # Calculate cumulative distribution function (CDF) for the probability column
    DF["CDF"] = DF[probability].cumsum()
    # Set up the interpolator function for flash gas fraction sampling
    interpolator = interp1d(DF["CDF"].tolist(), DF[fraction].tolist(), kind='linear', fill_value="extrapolate")
    # Generate random samples and interpolate to get flash gas fractions (shape: Nc x mc)
    FlashGasFraction = interpolator(np.random.rand(Nc, mc))
    # Ensure flash gas fractions are non-negative
    FlashGasFraction = np.maximum(FlashGasFraction, 0)
    # Calculate total emissions for each Monte Carlo simulation (shape: mc)
    stuckDumpValveEmissions = np.sum(FlashGasFraction * totalFlashGas, axis=0)

    return stuckDumpValveEmissions


def NosofEmittersGivenPopulationAndpLeak(mc, oPc, nPc, pLeak):
    """
    Calculate the number of emitters in a population based on a binomial distribution
    and a specified leak probability, then generate an nPc x mc matrix with the specified
    number of emitters (ones) in each column.

    Parameter
        - mc: int, Number of Monte Carlo simulations (number of columns)
        - oPc: int, Original population count for the binomial distribution
        - nPc: int, New population count (number of rows in the output array)
        - pLeak: float, Probability of a leak occurring
    return
        - np.ndarray, Array of shape (nPc, mc) with each column containing the exact number of ones specified by `nEmitters`
    """

    # Create the binomial distribution and generate `mc` samples
    binomial_dist = binom(oPc, pLeak)
    samples = binomial_dist.rvs(size=mc)  # Array of emitter counts per column

    # Scale and round samples to match the new population size
    nEmitters = np.round(samples / oPc * nPc).astype(int)  # Number of ones per column

    # Initialize the result matrix
    result = np.zeros((nPc, mc), dtype=int)

    # Generate indices for setting ones in each column
    col_indices = np.repeat(np.arange(mc), nEmitters)
    row_indices = np.concatenate([np.random.choice(nPc, count, replace=False) for count in nEmitters])

    # Set specified elements in result to 1
    result[row_indices, col_indices] = 1

    return result

def sampleFromLognormalDist(mu, sigma, Nc, mc):
    """
    Generate a Nc x mc matrix by randomly drawing from a lognormal distribution of mc samples.
    Parameter
        - mu: Mean of the log (for the underlying normal distribution)
        - sigma: Standard deviation of the log (for the underlying normal distribution)
        - Nc: Number of components in each sample
        - mc: Number of Monte Carlo samples
    return
        - Nc x mc array of randomly drawn samples
    """
    # Generate mc lognormal samples with specified mean and sigma
    base_samples = np.random.lognormal(mean=mu, sigma=sigma, size=mc)

    # Randomly draw a Nc x mc array from the base samples
    sampledEmissionFactors = np.random.choice(base_samples, size=(Nc, mc), replace=True)

    return sampledEmissionFactors



def sampleFromNormalDist(mu, std_dev, Nc, mc):
    """
    Generate an Nc x mc matrix by randomly drawing from a normal distribution.

    Parameters:
        - mu (float): Mean of the normal distribution.
        - std_dev (float): Standard deviation of the normal distribution.
        - Nc (int): Number of components in each Monte Carlo sample.
        - mc (int): Number of Monte Carlo samples.

    Returns:
        - np.ndarray: An Nc x mc array of randomly drawn samples from the specified normal distribution.
    """
    # Generate random samples from the normal distribution
    base_samples = np.random.normal(loc=mu, scale=std_dev, size=mc)
    # Randomly select values to fill an Nc x mc array with replacement
    sampledEmissionFactors = np.random.choice(base_samples, size=(Nc, mc), replace=True)

    return sampledEmissionFactors


def TotalEmissionsPerSurveyUsingPLeakandBinomial(DF, mc, oPc, nPc, pLeak, emissionFactors, probability, confidence=0.95,
                                                 DistributionType="Histogram"):
    """
    Calculate the total emissions per survey given a probability of leaks and emission factors.
    Parameter
        - DF: Dataframe of emission factors
        - mc: int, Number of Monte Carlo simulations
        - oPc: int, Original population count
        - nPc: int, Number of components in each survey
        - pLeak: float, Probability of each component having a leak
        - emissionFactors: column header for emission factors
        - probability: column header for probabilities (frequency/total)
        - confidence: float, Confidence level for interval (default is 0.95)
        - DistributionType: str, Type of distribution to sample from ("Histogram" or "Lognormal")
    return
        - tuple of (Totalemissions, mean, lower_bound, upper_bound)
    """
    # Ensure emission factors and probabilities are float columns
    DF[str(emissionFactors)] = DF[str(emissionFactors)].astype(float)
    DF[str(probability)] = DF[str(probability)].astype(float)

    # Calculate number of emitting components given probability of leak
    nEmitters = NosofEmittersGivenPopulationAndpLeak(mc=mc, oPc=oPc, nPc=nPc, pLeak=pLeak)

    # Initialize emission factors based on distribution type
    sampledEmissionFactors = np.zeros((nPc, mc))
    if DistributionType == "Histogram":
        # Use histogram-based sampling from DF data
        sampledEmissionFactors = samplingEmissionFactors(DF=DF, emissionFactors=emissionFactors,
                                                         probability=probability, mc=mc, Nc=nPc)
    elif DistributionType == "Lognormal":
        # Use lognormal distribution with provided mu and sigma
        mu = float(DF.loc[DF.index[0], str(emissionFactors)])
        sigma = float(DF.loc[DF.index[0], str(probability)])
        sampledEmissionFactors = sampleFromLognormalDist(mu=mu, sigma=sigma, Nc=nPc, mc=mc)

    # Calculate total emissions for each simulation (sum along rows, then sum columns)
    Totalemissions = np.sum(nEmitters * sampledEmissionFactors, axis=0)

    # Calculate mean and confidence interval
    mean = np.mean(Totalemissions)
    lower_bound = np.percentile(Totalemissions, (1 - confidence) / 2 * 100)
    upper_bound = np.percentile(Totalemissions, (1 + confidence) / 2 * 100)

    return Totalemissions, mean, lower_bound, upper_bound

def extractDatafromDrivers(DF, FieldColumnName="Field", FieldRowValue="EmissionFactor", ValueColumnName="Value",
                           ValueRowValue="Probability", Units=None, TimeBasis=None):
    """
    Parameters
        - DF:
        - FieldColumnName:
        - FieldRowValue:
        - ValueColumnName:
        - ValueRowValue:
        - Units:
        - TimeBasis:
    return
    """
    # Create a dictionary for mapping time component of the unit
    unitsDict = {"SECONDS": "s", "Seconds": "s", "seconds": "s", "s": "s", "MINUTES": "min", "Minutes": "min",
                 "min": "min", "HOURS": "h", "Hours": "h", "hours": "h", "h": "h", "DAYS": "d", "Days": "d",
                 "days": "d", "d": "d", "WEEKS": "wk", "Weeks": "wk", "weeks": "wk", "wk": "wk", "YEAR": "y",
                 "Year": "y", "year": "y", "y": "y", "Y": "y"}

    # Step 1: Locate the row where FieldColumnName == FieldRowValue and ValueColumnName == ValueRowValue
    start_row_index = DF[(DF[str(FieldColumnName)] == FieldRowValue) & (DF[str(ValueColumnName)] == ValueRowValue)].index[0]

    # Step 2: Extract all rows below the identified row
    extracted_DF = DF.iloc[start_row_index + 1:].reset_index(drop=True)

    # Rename columns for the new DataFrame
    extracted_DF.columns = [FieldRowValue, ValueRowValue]

    # Step 3: Extract rows where FieldColumnName is either Units or TimeBasis
    rateUnit = ""
    timeUnit = ""
    if Units is not None and TimeBasis is not None:
        subset_df = DF[DF[str(FieldColumnName)].isin([Units, TimeBasis])].reset_index(drop=True)
        for _, row in subset_df.iterrows():
            if row[str(FieldColumnName)] == Units:
                rateUnit = row[str(ValueColumnName)]

            if row[str(FieldColumnName)] == TimeBasis:
                timeUnit = unitsDict[row[str(ValueColumnName)]]

    return extracted_DF, rateUnit, timeUnit

def calculate_MTBF_MTTR(pLeak, T):
    """
    Calculate Mean Time Between Failures (MTBF) and Mean Time to Repair (MTTR)
    based on the observed leak probability (pLeak) over an observation period (T).

    This calculation is based on two key equations:
    - Equation 1: MTTR / MTBF = pLeak / (1 - pLeak)
    - Equation 2: MTBF = -T / log(1 - pLeak)

    Assumptions:
    1. Ergodicity: The system's behavior is statistically consistent over time.
    2. The observed failure probability (pLeak) is based on the observation period T.

    Parameters:
        - pLeak (float): The observed failure probability (leak rate) over the period T.
        - T (float): The length of the observation period in the same time units as MTBF and MTTR.

    Returns:
        - tuple: (MTBF, MTTR) where:
          - MTBF (float): Mean Time Between Failures, representing the expected duration between failures.
          - MTTR (float): Mean Time to Repair, representing the expected time to repair after a failure.
    """

    # Calculate MTBF using the provided formula (Equation 2)
    MTBF = -T / np.log(1 - pLeak)

    # Calculate MTTR using MTBF and the ratio from Equation 1
    MTTR = MTBF * (pLeak / (1 - pLeak))  # Mean Time to Repair based on MTBF and failure rate

    return MTBF, MTTR


def total_MTTRs_within_T(T, MTTR, MTBF):
    """
    Calculate the total time an emitter was active ("on") within a given observation period T.
    The emitter alternates between being active for a duration of MTTR (Mean Time to Repair)
    and inactive for a duration of MTBF (Mean Time Between Failures).

    The function sums all MTTR durations (either fully or partially) that fit within T,
    ensuring each MTTR period is separated by MTBF. If a partial MTTR duration fits at the end,
    it is added to the total active time.

    Parameter
        - T: float, Total available observation period
        - MTTR: float, Duration the emitter is active ("on") during each cycle
        - MTBF: float, Duration the emitter is inactive ("off") between active periods
    return
        - float, Total active time of the emitter within duration T
    """
    # Initialize cumulative_time to keep track of total time elapsed
    cumulative_time = 0
    # Initialize total_MTTR_time to accumulate total active ("on") time
    total_MTTR_time = 0

    # Continue the loop while there is still time left within T to add an MTTR
    while cumulative_time < T:
        if cumulative_time + MTTR <= T:
            # If a full MTTR fits within the remaining time,
            # add it to the total active time
            total_MTTR_time += MTTR
            # Update cumulative time to include the full MTTR and the following MTBF
            cumulative_time += MTTR + MTBF
        else:
            # If only part of MTTR fits within the remaining time,
            # add the remaining time as a partial MTTR and exit
            total_MTTR_time += T - cumulative_time
            break

    return total_MTTR_time

def stablePopulationMarkovTransitionMat(transitionMatrix, tolerance=1e-10):
    """Calculate the stable (stationary) distribution for a Markov chain given its transition matrix.

    This function finds the eigenvector of the transition matrix that corresponds to the eigenvalue 1.
    The resulting vector represents the long-term stable distribution of the population across states.

    Parameters:
        - transitionMatrix (np.ndarray): A square matrix where each entry (i, j) represents the transition probability
                                         from state i to state j. Rows should sum to 1.
        - tolerance (float): Tolerance level for determining the eigenvalue as 1. Default is 1e-10.
    Returns:
        - stable_dist (np.ndarray): A 1D numpy array representing the stable distribution, where each entry indicates
                                    the proportion of the population in the corresponding state at equilibrium.
                                    Returns an empty array if the transition matrix is empty.
    """

    # Check if the transition matrix is empty and return an empty array if so
    if transitionMatrix.size == 0:
        return np.array([])
    # Perform eigen decomposition on the transpose of the transition matrix
    eigenvalues, eigenvectors = np.linalg.eig(transitionMatrix.T)
    # Identify the index of eigenvalues close to 1 (within the specified tolerance)
    idx = np.isclose(eigenvalues, 1, atol=tolerance)
    # Extract the corresponding eigenvector (for eigenvalue 1) and flatten it to 1D
    stable_dist = np.real(eigenvectors[:, idx].flatten())
    # Normalize the eigenvector to ensure it sums to 1, making it a valid probability distribution
    stable_dist /= stable_dist.sum()
    return stable_dist


def evaluate_ci(data, confidence=0.95):
    """
    Calculate the confidence interval for a given dataset.
    Parameters:
        - data (array-like): The dataset to evaluate, can be a list, numpy array, or similar iterable.
        - confidence (float): Confidence level for the interval, default is 0.95 (95% confidence).
    Returns:
        - tuple: A tuple containing the mean, lower bound, and upper bound of the confidence interval.
    """
    # Compute the mean of the data
    mean = np.mean(data)
    # Compute the lower percentile based on the confidence level
    lower = np.percentile(data, (1 - confidence) / 2 * 100)
    # Compute the upper percentile based on the confidence level
    upper = np.percentile(data, (1 + confidence) / 2 * 100)

    return (mean, lower, upper)


def evalDuration(overallDur, MTTR):
    return MTTR if MTTR <= overallDur else overallDur


def concatenate_and_sum(arrays, confidence=0.95, factor=1):
    """
    Concatenate multiple arrays or DataFrames by their common column headers and compute summary statistics.

    Parameters:
        - arrays (list): List of arrays or DataFrames to concatenate. Each array must have column headers.
        - confidence (float): Confidence level for computing the bounds (default is 0.95 for a 95% confidence interval).
        - factor (int): An integer to scale the data by

    Returns:
        - mean (float): Mean of the column sums in the concatenated DataFrame.
        - lower_bound (float): Lower bound of the confidence interval for the column sums.
        - upper_bound (float): Upper bound of the confidence interval for the column sums.
    """
    # Convert arrays to DataFrames if they aren't already
    dataframes = [pd.DataFrame(arr) if not isinstance(arr, pd.DataFrame) else arr for arr in arrays]

    # Find common column headers by taking the intersection of column names
    common_columns = set(dataframes[0].columns)
    for df in dataframes[1:]:
        common_columns &= set(df.columns)

    # If no common columns exist, raise an error
    if not common_columns:
        raise ValueError("No common column headers found across the input arrays.")

    # Filter dataframes to keep only the columns in the common set
    filtered_dataframes = [df[list(common_columns)] for df in dataframes]

    # Concatenate DataFrames along rows
    concatenated_df = pd.concat(filtered_dataframes, axis=0)

    # Calculate the sum of each column in the concatenated DataFrame
    column_sums = concatenated_df.sum(axis=0).values * factor

    # Compute the mean of the column sums
    mean = np.mean(column_sums)

    # Compute confidence interval bounds for the column sums
    lower_bound = np.percentile(column_sums, (1 - confidence) / 2 * 100)
    upper_bound = np.percentile(column_sums, (1 + confidence) / 2 * 100)

    return mean, lower_bound, upper_bound


# Develop and keep track of a masterDF of all emissions categories, equipment type, emission rate, MTTRs, and MTBF
MasterDF = pd.DataFrame({"Equipment": [], "Emission Category": [], "Emission Rate (mean)": [],
                         "Emission Rate (lower)": [], "Emission Rate (upper)": [], "MTTR (s)": [], "MTBF (s)": [],
                         "Total Duration (s)": []})

print("Inventory Calculation for Continuous Wells")
# Remove rows of which the column "Unit ID" has a missing value
ContinuousWellsDF = ContinuousWellsDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
ContinuousWellsDF = ContinuousWellsDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for each continuous well. N and mc captures the number of wells per facility and mc runs, respectively
SimulatedTotalEmissions4ContinuousWells = np.zeros((len(ContinuousWellsDF), mc))  # Total emissions for all continuous wells (kg)
SimulatedTotalEmissions4ContinuousWells_rate = np.zeros((len(ContinuousWellsDF), mc))  # Total emission rate for all continuous wells (kg/hr)
# Loop through each continuous well to calculate the annual emissions
for i, cw_row in ContinuousWellsDF.iterrows():
    # Define a matrix of size 3 x mc to be used to continuous wells.
    TotalEmissions4ContinuousWells = np.zeros((3, mc))
    TotalEmissions4ContinuousWells_rate = np.zeros((3, mc))
    well_ID = cw_row["Unit ID"]
    well_actuator_type = cw_row["Actuator Type [Gas, Electric, Air]"]
    well_component_leak_survey_freq = int(cw_row["Component Leak Survey Frequency [days]"])
    well_component_count = int(cw_row["Component Count"])
    well_component_pLeak = float(cw_row["Component pLeak"])
    well_oil_prod = float(cw_row["Oil Production [bbl/day]"])
    well_water_prod = float(cw_row["Water Production [bbl/day]"])
    well_factor_tag = cw_row["Factor Tag"]
    leak_GC = GC_Dict[cw_row[str("Leak GC Name")]]
    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4ContinuousWells = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "ContinuousWells") & (FactorsDF["factorTag"] == well_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["Well_component_leak", "Well_pneumatic", "Well_state_based_emitter"]
    for idx, emitterTag in enumerate(emitterModelFactorTag):
        # Get the dataframe for this emitterTag
        DataFrame4ThisEmitterTag = Factors4ContinuousWells.loc[Factors4ContinuousWells["emitterModelFactorTag"] == emitterTag]
        # Extract the paths to the emissions factor and activity factor if available
        pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
        # Modify and read the emission factors defined by the path
        pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
        EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])

        if emitterTag == "Well_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Field",
                                                                   FieldRowValue="EmissionFactor",
                                                                   ValueColumnName="Value",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            #Totalemissions, mean, lower_b, upper_b =  TotalEmissionsPerSurveyUsingPLeak(DF=factor_DF, mc=mc,
            #                                                                            Nc=well_component_count,
            #                                                                            pLeak=well_component_pLeak,
            #                                                                            emissionFactors="EmissionFactor",
            #                                                                            probability="Probability",
            #                                                                            confidence=0.95)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=well_component_count,
                                                                                                  nPc=well_component_count,
                                                                                                  pLeak=well_component_pLeak,
                                                                                                  emissionFactors="EmissionFactor",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)


            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = well_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=well_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate for one continuous well components (Activity Count * Duration * Emission Factor) and append to master dataframe

            #annualTotalemissions = leak_GC * Totalemissions * evalDuration(overallDur, MTTR)
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration

            TotalEmissions4ContinuousWells[idx, :] = annualTotalemissions
            # Total emission rate
            TotalEmissions4ContinuousWells_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Wellhead"],
                                        "Emission Category": ["Wellhead Component Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTBF (s)": [MTBF],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        if emitterTag == "Well_pneumatic":  # To calculate for pneumatic leaks
            # TODO: Might not evaluate emissions due to pneumatics since it is air powered
            pass

        if emitterTag == "Well_state_based_emitter":  # To calculate for state based emitters
            # TODO: Might not evaluate emissions due to state based emitters since it is mechanistic
            pass

    SimulatedTotalEmissions4ContinuousWells[i, :] = np.sum(TotalEmissions4ContinuousWells, axis=0)
    SimulatedTotalEmissions4ContinuousWells_rate[i, :] = np.sum(TotalEmissions4ContinuousWells_rate, axis=0)


print("Inventory Calculation for Separators")
# Remove rows of which the column "Unit ID" has a missing value
ContinuousSeparatorsDF = ContinuousSeparatorsDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
ContinuousSeparatorsDF = ContinuousSeparatorsDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for each stage of seperation. N and mc captures the number all the stages of seperation per facility and mc runs, respectively
SimulatedTotalEmissions4ContinuousSep = np.zeros((len(ContinuousSeparatorsDF), mc)) # Total emissions from separators in kg methane
SimulatedTotalEmissions4ContinuousSep_rate = np.zeros((len(ContinuousSeparatorsDF), mc)) # Total emissions from separators in kg/h methane
# Loop through each continuous separators to calculate the annual emissions
counter_stage1 = 0
counter_stage2 = 0
counter_stage3 = 0
for i, cs_row in ContinuousSeparatorsDF.iterrows():
    # Define a matrix of size 3 x mc to be used to store all emissions for each stage of seperation.
    TotalEmissions4ContinuousSepStage = np.zeros((3, mc))
    TotalEmissions4ContinuousSepStage_rate = np.zeros((3, mc))
    # Define the variables
    sep_ID = cs_row["Unit ID"]
    sep_actuator_type = cs_row["Actuator Type [Gas, Electric, Air]"]
    sep_component_leak_survey_freq = int(cs_row["Component Leak Survey Frequency [days]"])
    sep_component_count = int(cs_row["Component Count"])
    sep_component_pLeak = float(cs_row["Component pLeak"])
    sep_prim_water_takeoff_ratio = float(cs_row["Primary Water Takeoff Ratio"])
    sep_stuck_dump_comp_count = int(cs_row["Stuck Dump Valve Component Count"])
    sep_stuck_dump_pLeak = cs_row["Stuck Dump Valve pLeak"]
    sep_stuck_dump_min_failDur_days = cs_row["Stuck Dump Valve Failure Duration Min [days]"]
    sep_stuck_dump_max_failDur_days = cs_row["Stuck Dump Valve Failure Duration Max [days]"]
    sep_stage = cs_row["Flow GC Tag"]
    leak_GC = GC_Dict[cs_row[str("Leak GC Name")]]
    sep_factor_tag = cs_row["Factor Tag"]
    sep_Frac_of_flash = "Final Project/Data/Inventory Data/Curated Data/" + cs_row["Fraction of Flash Released"]
    pathToFractionOfFlashReleased = pathlib.PurePath(rootpath, sep_Frac_of_flash.replace("/", "\\"))
    # Read the dataframe of the fraction of flash released to calculate emissions due to stuck dump valve
    FlashFractionTestDF = selectfiletype(dataFilePath=pathToFractionOfFlashReleased,
                                         opExt=pathlib.Path(pathToFractionOfFlashReleased).suffix)
    # Extract the distribution data as a DF
    FlashFraction_DF, _, _ = extractDatafromDrivers(DF=FlashFractionTestDF, FieldColumnName="Distribution Type",
                                                    FieldRowValue="Fraction", ValueColumnName="Histogram",
                                                    ValueRowValue="Probability", Units=None, TimeBasis=None)

    # TODO: After initial inventory calculation, emissions from this source was more than super emitter rate 100 kg/h, which is contrary to the hint provided in the problem statement (no large upset failures), hence it is removed.

    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4ContinuousSep = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "Separators") & (FactorsDF["factorTag"] == sep_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["Sep_component_leak", "Sep_pneumatic"]
    for emitterTag in emitterModelFactorTag:
        # Get the dataframe for this emitterTag
        DataFrame4ThisEmitterTag = Factors4ContinuousSep.loc[Factors4ContinuousSep["emitterModelFactorTag"] == emitterTag]
        # Extract the paths to the emissions factor and activity factor if available
        pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
        # Modify and read the emission factors defined by the path
        pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
        EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])

        if emitterTag == "Sep_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Field",
                                                                   FieldRowValue="EmissionFactor",
                                                                   ValueColumnName="Value",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=sep_component_count,
                                                                                                  nPc=sep_component_count,
                                                                                                  pLeak=sep_component_pLeak,
                                                                                                  emissionFactors="EmissionFactor",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = sep_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=sep_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate for one continuous well components (Activity Count * Duration * Emission Factor) and append to master dataframe
            #annualTotalemissions = leak_GC * Totalemissions * evalDuration(overallDur, MTTR)
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration

            TotalEmissions4ContinuousSepStage[1, :] = annualTotalemissions
            TotalEmissions4ContinuousSepStage_rate[1, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Separators"],
                                        "Emission Category": ["Separator Component Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)


        if emitterTag == "Sep_pneumatic":
            # TODO: Might not evaluate emissions due to pneumatics since it is air powered
            pass

    # Sum all emissions from this stage and append to the SimulatedTotalEmissions4ContinuousSep
    SimulatedTotalEmissions4ContinuousSep[i, :] = np.sum(TotalEmissions4ContinuousSepStage, axis=0)
    SimulatedTotalEmissions4ContinuousSep_rate[i, :] = np.sum(TotalEmissions4ContinuousSepStage_rate, axis=0)

print("Inventory Calculation for Tanks")
# Remove rows of which the column "Unit ID" has a missing value
TankBatteryDF = TankBatteryDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
TankBatteryDF = TankBatteryDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for the tanks. N and mc captures the number of tank batteries per facility and mc runs, respectively
SimulatedTotalEmissions4TankBatteryDF = np.zeros((len(TankBatteryDF), mc)) # Total emissions from tanks in kg methane
SimulatedTotalEmissions4TankBatteryDF_rate = np.zeros((len(TankBatteryDF), mc)) # Total emissions from tanks in kg methane
# Loop through each tank battery to calculate the annual emissions
for i, tb_row in TankBatteryDF.iterrows():
    # Define a matrix of size 3 x mc to be used to store all emissions for each stage of seperation.
    TotalEmissions4ContinuousSepStage = np.zeros((3, mc))
    # Define the variables
    tb_ID = tb_row["Unit ID"]
    tb_actuator_type = tb_row["Actuator Type"]
    tb_battery_type = tb_row["Battery Type"]
    tb_Fluid = tb_row["Fluid"]
    tb_component_leak_survey_freq = int(tb_row["Component Leak Survey Frequency [days]"])
    tb_component_count = int(tb_row["Component Count"])
    tb_component_pLeak = float(tb_row["Component pLeak"])
    tb_thief_hatch_count = int(tb_row["Number of Thief Hatches"])
    tb_vents_count = int(tb_row["Number of Vents"])
    tb_thief_hatch_MTTR_min = int(tb_row["Tank Thief Hatch MTTR min [days]"])
    tb_thief_hatch_MTTR_max = int(tb_row["Tank Thief Hatch MTTR max [days]"])
    tb_thief_hatch_pLeak = float(tb_row["Tank Thief Hatch pLeak"])
    tb_vent_MTTR_min = int(tb_row["Tank Battery Vent MTTR min [days]"])
    tb_vent_MTTR_max = int(tb_row["Tank Battery Vent MTTR max [days]"])
    tb_vent_pLeak = float(tb_row["Tank Battery Vent pLeak"])
    tb_thief_hatch_LE_MTTR_min = int(tb_row["Tank Thief Hatch Large Emitter MTTR min [days]"])
    tb_thief_hatch_LE_MTTR_max = int(tb_row["Tank Thief Hatch Large Emitter MTTR max [days]"])
    tb_thief_hatch_LE_pLeak = float(tb_row["Tank Thief Hatch Large Emitter pLeak"])
    tb_vent_LE_MTTR_min = int(tb_row["Tank Battery Vent Large Emitter MTTR min [days]"])
    tb_vent_LE_MTTR_max = int(tb_row["Tank Battery Vent Large Emitter MTTR max [days]"])
    tb_vent_LE_pLeak = float(tb_row["Tank Battery Vent Large Emitter pLeak"])
    leak_GC = GC_Dict[tb_row[str("Leak GC Name")]]

    tb_mech_thief_hatch_MTTR_min = int(tb_row["Mechanistic Thief Hatch Leak MTTR min [days]"])
    tb_mech_thief_hatch_MTTR_max = int(tb_row["Mechanistic Thief Hatch Leak MTTR max [days]"])
    tb_mech_thief_hatch_pLeak = float(tb_row["Mechanistic Thief Hatch pLeak"])
    tb_mech_PRV_thresh = int(tb_row["PRV Threshold [scfh]"])
    tb_mech_Tank_inlet_flow = int(tb_row["Tank Inlet Flow at Max Downstream Equipment Capacity"])
    tb_mech_Max_down_equip_cap = int(tb_row["Max Downstream Equipment Capacity [scfh]"])
    tb_factor_tag = "gef_tank" # or tb_row["Factor Tag"]

    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4TankBattery = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "TankBattery") & (FactorsDF["factorTag"] == tb_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["Tank_thief_hatch_leak", "Tank_component_leak", "Tank_thief_hatch_large",
                             "Tank_battery_vent_leak", "Tank_battery_vent_large", "Tank_pneumatic"]
    # Define a matrix of size 3 x mc to be used to store all emissions for each stage of seperation.
    TotalEmissions4TankBattery = np.zeros((len(emitterModelFactorTag)+1, mc))
    TotalEmissions4TankBattery_rate = np.zeros((len(emitterModelFactorTag) + 1, mc))

    for idx, emitterTag in enumerate(emitterModelFactorTag):
        # Get the dataframe for this emitterTag
        DataFrame4ThisEmitterTag = Factors4TankBattery.loc[Factors4TankBattery["emitterModelFactorTag"] == emitterTag]
        # Extract the paths to the emissions factor and activity factor if available
        pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
        # Modify and read the emission factors defined by the path
        pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
        EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])

        if emitterTag == "Tank_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=tb_component_count,
                                                                                                  nPc=tb_component_count,
                                                                                                  pLeak=tb_component_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = tb_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=tb_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            #annualTotalemissions = leak_GC * Totalemissions * evalDuration(overallDur, MTTR)
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4TankBattery[idx, :] = annualTotalemissions
            TotalEmissions4TankBattery_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["TankBattery"],
                                        "Emission Category": ["Tank Battery Component Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        if emitterTag == "Tank_pneumatic":
            # TODO: Might not evaluate emissions due to pneumatics since it is air powered
            pass

        if emitterTag == "Tank_thief_hatch_leak":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=tb_thief_hatch_count,
                                                                                                  nPc=tb_thief_hatch_count,
                                                                                                  pLeak=tb_thief_hatch_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_min = tb_thief_hatch_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = tb_thief_hatch_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - tb_thief_hatch_pLeak)/tb_thief_hatch_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            #annualTotalemissions = leak_GC * Totalemissions * evalDuration(overallDur, MTTR)
            TotalEmissions4TankBattery[idx, :] = annualTotalemissions
            TotalEmissions4TankBattery_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["TankBattery"],
                                        "Emission Category": ["Tank Thief Hatch"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        if emitterTag == "Tank_thief_hatch_large":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="mu", ValueColumnName="Lognormal",
                                                                   ValueRowValue="sigma", Units="Units",
                                                                   TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=tb_thief_hatch_count,
                                                                                                  nPc=tb_thief_hatch_count,
                                                                                                  pLeak=tb_thief_hatch_LE_pLeak,
                                                                                                  emissionFactors="mu",
                                                                                                  DistributionType="Lognormal",
                                                                                                  probability="sigma",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_min = tb_thief_hatch_LE_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = tb_thief_hatch_LE_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - tb_thief_hatch_LE_pLeak) / tb_thief_hatch_LE_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4TankBattery[idx, :] = annualTotalemissions
            TotalEmissions4TankBattery_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["TankBattery"],
                                        "Emission Category": ["Tank Thief Hatch (Large)"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        if emitterTag == "Tank_battery_vent_leak":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=tb_vents_count,
                                                                                                  nPc=tb_vents_count,
                                                                                                  pLeak=tb_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_min = tb_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = tb_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - tb_vent_pLeak) / tb_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4TankBattery[idx, :] = annualTotalemissions
            TotalEmissions4TankBattery_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["TankBattery"],
                                        "Emission Category": ["Tank Vents Emitter"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        if emitterTag == "Tank_battery_vent_large":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="mu", ValueColumnName="Lognormal",
                                                                   ValueRowValue="sigma", Units="Units",
                                                                   TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=tb_vents_count,
                                                                                                  nPc=tb_vents_count,
                                                                                                  pLeak=tb_vent_LE_pLeak,
                                                                                                  emissionFactors="mu",
                                                                                                  DistributionType="Lognormal",
                                                                                                  probability="sigma",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_min = tb_vent_LE_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = tb_vent_LE_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - tb_vent_LE_pLeak) / tb_vent_LE_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4TankBattery[idx, :] = annualTotalemissions
            TotalEmissions4TankBattery_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["TankBattery"],
                                        "Emission Category": ["Tank Vents Large Emitter"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

    # Evaluate emissions due to mechanistic thief hatch
    # TODO: Might not evaluate emissions from the mechanistic thief hatch leak since it is mechanistic

    # Sum all emissions from this stage and append to the SimulatedTotalEmissions4TankBatteryDF
    SimulatedTotalEmissions4TankBatteryDF[i, :] = np.sum(TotalEmissions4TankBattery, axis=0)
    SimulatedTotalEmissions4TankBatteryDF_rate[i, :] = np.sum(TotalEmissions4TankBattery_rate, axis=0)

print("Inventory Calculation for Compressors - VRUs")
# Remove rows of which the column "Unit ID" has a missing value
VRUsDF = VRUsDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
VRUsDF = VRUsDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for the tanks. N and mc captures the number of FlaresDF per facility and mc runs, respectively
SimulatedTotalEmissions4VRUsDF = np.zeros((len(VRUsDF), mc)) # Calculate the total emissions from VRUs in kg methane
SimulatedTotalEmissions4VRUsDF_rate = np.zeros((len(VRUsDF), mc)) # Calculate the total emissions from VRUs in kg/h methane
# Loop through each tank battery to calculate the annual emissions
for i, vru_row in VRUsDF.iterrows():
    # Define the variables
    VRU_ID = vru_row["Unit ID"]
    # The frequency of compressor component leak survey.
    VRU_component_leak_survey_freq = int(vru_row["Component Leak Survey Frequency [days]"])
    # Number of all compressor components that can leak
    VRU_component_count = int(vru_row["Component Count"])
    # The probability of detecting a leaking component in the compressor at any given time.
    VRU_component_pLeak = float(vru_row["Component pLeak"])

    # Compressor seal type. For reciprocating compressors, the seal type should always be ”Rod Packing”. For
    # centrifugal compressors it could be either ”Wet” or ”Dry”.
    VRU_seal_type = vru_row["Seal Type [Dry, Wet, Rod Packing]"]
    # Compressor rated power.
    VRU_compressor_pow = int(vru_row["Compressor Power [kW]"])
    # Compressor driver type. Turbine, 2-stroke lean burn (2SLB), 4-stroke lean burn (4SLB), 4-stroke rich burn
    # (4SRB), or Electric.
    VRU_driver_type = vru_row["Driver Type [Turbine, 4SLB, 2SLB, 4SRB, Electric]"]

    # Compressor’s driver efficiency.
    VRU_engine_eff = float(vru_row["Engine Efficiency"])
    # Compressor's efficiency
    VRU_compressor_eff = float(vru_row["Compressor Efficiency"])

    # Specifies a tag that links to a file containing the driver-specific destruction efficiency.
    VRU_exhaust_factors = vru_row["Exhaust Factors"]
    VRU_compressor_type = vru_row["Compressor Type [Centrifugal, Reciprocating, Other]"]
    VRU_average_loading = float(vru_row["Average Loading"])
    VRU_std_loading = float(vru_row["Std Loading"])

    # The fraction of the total simulation time during which the compressor is actively in operation.
    VRU_op_frac = float(vru_row["Operating Fraction"])
    # The model for a compressor includes five states: start, Operating (OP), non-operating pressurized
    # (NOP), blowdown, and non-operating depressurized (NOD). This field represents the
    # fraction of time when the compressor is not in operation and does not undergo a blowdown
    # process NOP, compared to the combined duration of the NOP and NOD states.
    VRU_nop_frac = float(vru_row["NOP Fraction of NOP/NOD"])
    # Minimum duration during which the compressor remains in Operating state before switching
    # to non-operating states.
    VRU_dur_min = int(vru_row["Total Duration Lower Limit [hours]"])
    # Minimum duration during which the compressor remains in Operating state before switching
    # to non-operating states.
    VRU_dur_max = int(vru_row["Total Duration Upper Limit [hours]"])

    # Compressor starter type. The primary function of a starter is to safely and effectively initiate the compressor’s operation.
    VRU_starter_type = vru_row["Starter Type [Gas, Electric, Air]"]
    # Emission duration during a stater event.
    VRU_starter_event_ed = int(vru_row["Starter Event Emission Duration [s]"])
    # Whole gas emission volume during a starter event. 0 (for electric or air starters).
    VRU_starter_event_emv = int(vru_row["Starter Event Emission Volume [SCF]"])

    # Duration of a blowdown event.
    VRU_blowdown_ed = int(vru_row["Blowdown Event Duration [s]"])
    # Volume of whole gas emitted during a blowdown event.
    VRU_blowdown_emv = int(vru_row["Blowdown Event Emission Volume [SCF]"])
    # Number of blowdown vents.
    VRU_blowdown_vent_count = int(vru_row["Blowdown Vent Component Count"])
    # Minimum duration to repair a blowdown vent component leak.
    VRU_blowdown_vent_MTTR_min = int(vru_row["Blowdown Vent MTTRMin [days]"])
    # Maximum duration to repair a blowdown vent component leak.
    VRU_blowdown_vent_MTTR_max = int(vru_row["Blowdown Vent MTTRMax [days]"])
    # The probability of detecting a leaking component in the blowdown vents at any given time.
    VRU_blowdown_vent_pLeak = float(vru_row["Blowdown Vent pLeak"])

    # Number of single-unit vent components that can leak.
    VRU_common_su_vent_count = int(vru_row["Common Single-Unit Vent Component Count"])
    # The minimum duration required to repair a common single-unit vent component that is leaking.
    VRU_common_su_vent_MTTR_min = int(vru_row["Common Single-Unit Vent MTTR Min [days]"])
    # The maximum duration required to repair a common single-unit vent component that is leaking.
    VRU_common_su_vent_MTTR_max = int(vru_row["Common Single-Unit Vent MTTR Max [days]"])
    # The probability of detecting a leaking component in the common single-unit vent at any given time.
    VRU_common_su_pLeak = float(vru_row["Common Single-Unit Vent pLeak"])

    # Number of seal vent components that can leak.
    VRU_seal_vent_count = int(vru_row["Seal Vent Component Count"])
    # The minimum duration for repairing a seal vent leak.
    VRU_seal_vent_MTTR_min = int(vru_row["Seal Vent MTTR Min [days]"])
    # The maximum duration for repairing a seal vent leak.
    VRU_seal_vent_MTTR_max = int(vru_row["Seal Vent MTTR Max [days]"])
    # The probability of detecting a leaking component in the seal vent at any given time.
    VRU_seal_vent_pLeak = float(vru_row["Seal Vent pLeak"])

    # Number of seal vents that can cause large emissions.
    VRU_seal_LE_vent_count = int(vru_row["Seal Vent(Large Emitter) Component Count"])
    # The minimum duration for repairing a large emitter seal vent leak.
    VRU_seal_LE_vent_MTTR_min = int(vru_row["Seal Vent(Large Emitter) MTTR Min [days]"])
    # The maximum duration for repairing a large emitter seal vent leak
    VRU_seal_LE_vent_MTTR_max = int(vru_row["Seal Vent(Large Emitter) MTTR Max [days]"])
    # The probability of detecting a large emitter component in the large emitter seal vent at any given time.
    VRU_seal_LE_vent_pLeak = float(vru_row["Seal Vent(Large Emitter) pLeak"])

    # Number of compressor starter vent components that can leak.
    VRU_comp_starter_vent_count = int(vru_row["Compressor Starter Vent Component Count"])
    # The minimum duration for repairing a compressor starter vent leak.
    VRU_comp_starter_vent_MTTR_min = int(vru_row["Compressor Starter Vent MTTR Min [days]"])
    # The maximum duration for repairing a compressor starter vent leak.
    VRU_comp_starter_vent_MTTR_max = int(vru_row["Compressor Starter Vent MTTR Max [days]"])
    # The probability of detecting a leaking component in the starter vent at any given time.
    VRU_comp_starter_vent_pLeak = float(vru_row["Compressor Starter Vent pLeak"])

    # Number of single-unit vent components that can leak.
    VRU_common_su_LE_vent_count = int(vru_row["Common Single-unit Vent(Large Emitter) Component Count"])
    # The minimum duration required to repair a common single-unit vent component that is leaking.
    VRU_common_su_LE_vent_MTTR_min = int(vru_row["Common Single-unit Vent(Large Emitter) MTTR Min [days]"])
    # The maximum duration required to repair a common single-unit vent component that is leaking.
    VRU_common_su_LE_vent_MTTR_max = int(vru_row["Common Single-unit Vent(Large Emitter) MTTR Max [days]"])
    # The probability of detecting a leaking component in the common single-unit vent at any given time.
    VRU_common_su_LE_pLeak = float(vru_row["Common Single-unit Vent(Large Emitter) pLeak"])
    VRU_factor_tag = vru_row["Factor Tag"]
    leak_GC = GC_Dict[vru_row[str("Leak GC Name")]]

    # Emission factor for combustion slip
    EF_slip = 0.24 # in scf CH4/hp-h according to GHGI where 1hp = 0.7457 kW and 1 h = 1/24 day
    dest_eff = 0.997 # Obtained from the exhaust factor file: DestEffAll4SRB

    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4VRU = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "Compressors") & (FactorsDF["factorTag"] == VRU_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["Comp_component_leak", "Comp_blowdown", "Comp_single_unit_vent_leak",
                             "Rod_packing_large_emitter", "Comp_starter_vent_leak",
                             "Comp_single_unit_vent_large_emitter", "Rod_packing"]
    # Define a matrix of size 3 x mc to be used to store all emissions for each stage of seperation.
    TotalEmissions4VRU = np.zeros((len(emitterModelFactorTag) + 2, mc))
    TotalEmissions4VRU_rate = np.zeros((len(emitterModelFactorTag) + 2, mc))

    # TODO: Evaluate the state transition matrix of the compressor so to compute the total annual emissions due to blowdown events

    # TODO: After initial inventory calculation, emissions from this source was more than super emitter rate 100 kg/h, which is contrary to the hint provided in the problem statement (no large upset failures), hence it is removed.

    # To evaluate duration of emissions for each state, define the transition matrix
    # ************ Operating |        NOP      |   NOD ***
    # Operating        0     |   VRU_nop_frac  |  1 - VRU_nop_frac
    # NOP              1     |         0       |     0
    # NOD              1     |         0       |     0
    TranMatrix = np.array([[0, VRU_nop_frac, 1 - VRU_nop_frac], [1, 0, 0], [1, 0, 0]])
    stableStates = stablePopulationMarkovTransitionMat(transitionMatrix=TranMatrix, tolerance=1e-20)  # The steady-state probabilities for each state.
    days_in_state_op = (0.5 * (VRU_dur_max + VRU_dur_min)/24) * stableStates[0]
    days_in_state_nop = 2 * stableStates[1]  # Assuming the compressor stays on average 2 days in NOP
    days_in_state_nod = 2 * stableStates[2]  # Assuming the compressor stays on average 2 days in NOD
    nos_of_BE = (days_in_state_nod/(days_in_state_op + days_in_state_nop + days_in_state_nod)) * overallDuration/2 # nos of blowdown events assuming NOD duration of 2 days (from MAES)
    Total_BE_emission = leak_GC * VRU_blowdown_emv * nos_of_BE

    # TODO: Evaluate emissions due to combustion slip
    array_of_comp_load = sampleFromNormalDist(mu=VRU_average_loading, std_dev=VRU_std_loading, Nc=1, mc=mc)
    # Calculation logic:
    # Useful power produced by the compressor engine (W) = rated power * loading factor
    # Energy input into the engine (Q) = W/engine_eff
    # Given that combustion slip emission factor is in scf CH4/hp-h, inorder to convert to scf CH4/kW.day
    # Convert to scf whole gas/kW.day, multiply by gas composition for stage 3 seperation (kg Methane/ scf whole gas) and 1 kg methane to 49.32 scf methane

    Compressor_slip_rate = VRU_compressor_pow * (1 / VRU_engine_eff) * array_of_comp_load * EF_slip * (24/0.7457) * (1 - dest_eff)
    Compressors_slip = days_in_state_op * Compressor_slip_rate
    TotalEmissions4VRU[1, :] = np.sum(Compressors_slip, axis=0)
    TotalEmissions4VRU_rate[1, :] = np.sum(Compressor_slip_rate/24, axis=0) # Converts Compressors_slip from per day to per hour

    # Append emissions data to defined dataframe
    Stats = evaluate_ci(data=Compressor_slip_rate)
    EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                "Emission Category": ["Driver Exhaust"],
                                "Emission Rate (mean)": [Stats[0]/24],
                                "Emission Rate (lower)": [Stats[1]/24],
                                "Emission Rate (upper)": [Stats[2]/24],
                                "MTTR (s)": [days_in_state_op * 86400],
                                "MTBF (s)": [(days_in_state_nop + days_in_state_nod) * 86400],
                                "Total Duration (s)": None})
    MasterDF = pd.concat([MasterDF, EmissionsDF])
    MasterDF = MasterDF.reset_index(drop=True)

    # Loop through the emitters
    for idx, emitterTag in enumerate(emitterModelFactorTag):
        if emitterTag == "Rod_packing":
            pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/Midstream/GEFCombinedMidstream/EmissionsData/GEFC_EF_Compressor Rod Packing Vent.csv"
            # Modify and read the emission factors defined by the path
            pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
            EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        else:
            # Get the dataframe for this emitterTag
            DataFrame4ThisEmitterTag = Factors4VRU.loc[Factors4VRU["emitterModelFactorTag"] == emitterTag]
            # Extract the paths to the emissions factor and activity factor if available
            pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
            # Modify and read the emission factors defined by the path
            pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
            EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
            pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])
        if emitterTag == "Comp_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_component_count,
                                                                                                  nPc=VRU_component_count,
                                                                                                  pLeak=VRU_component_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = VRU_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=VRU_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx+2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Component Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Comp_blowdown":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_blowdown_vent_count,
                                                                                                  nPc=VRU_blowdown_vent_count,
                                                                                                  pLeak=VRU_blowdown_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = VRU_blowdown_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = VRU_blowdown_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - VRU_blowdown_vent_pLeak) / VRU_blowdown_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Blowdown Vent Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Comp_single_unit_vent_leak":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_common_su_vent_count,
                                                                                                  nPc=VRU_common_su_vent_count,
                                                                                                  pLeak=VRU_common_su_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = VRU_common_su_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = VRU_common_su_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - VRU_common_su_pLeak) / VRU_common_su_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Single-Unit Vent Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Rod_packing":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_seal_vent_count,
                                                                                                  nPc=VRU_seal_vent_count,
                                                                                                  pLeak=VRU_seal_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = VRU_seal_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = VRU_seal_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - VRU_seal_vent_pLeak) / VRU_seal_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Rod Packing Vent"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Rod_packing_large_emitter":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="mu", ValueColumnName="Lognormal",
                                                                   ValueRowValue="sigma", Units="Units",
                                                                   TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_seal_LE_vent_count,
                                                                                                  nPc=VRU_seal_LE_vent_count,
                                                                                                  pLeak=VRU_seal_LE_vent_pLeak,
                                                                                                  emissionFactors="mu",
                                                                                                  DistributionType="Lognormal",
                                                                                                  probability="sigma",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = VRU_seal_LE_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = VRU_seal_LE_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - VRU_seal_LE_vent_pLeak) / VRU_seal_LE_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Rod Packing Large Emitter"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)


        elif emitterTag == "Comp_starter_vent_leak":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_comp_starter_vent_count,
                                                                                                  nPc=VRU_comp_starter_vent_count,
                                                                                                  pLeak=VRU_comp_starter_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = VRU_comp_starter_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = VRU_comp_starter_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - VRU_comp_starter_vent_pLeak) / VRU_comp_starter_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Starter Vent Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)


        elif emitterTag == "Comp_single_unit_vent_large_emitter":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="mu", ValueColumnName="Lognormal",
                                                                   ValueRowValue="sigma", Units="Units",
                                                                   TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=VRU_common_su_LE_vent_count,
                                                                                                  nPc=VRU_common_su_LE_vent_count,
                                                                                                  pLeak=VRU_common_su_LE_pLeak,
                                                                                                  emissionFactors="mu",
                                                                                                  DistributionType="Lognormal",
                                                                                                  probability="sigma",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = VRU_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = VRU_common_su_LE_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = VRU_common_su_LE_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - VRU_common_su_LE_pLeak) / VRU_common_su_LE_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4VRU[idx+2, :] = annualTotalemissions
            TotalEmissions4VRU_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compresor Single-Unit Vent Large Emitter"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

    # Sum all emissions from VRUS
    SimulatedTotalEmissions4VRUsDF[i, :] = np.sum(TotalEmissions4VRU, axis=0)
    SimulatedTotalEmissions4VRUsDF_rate[i, :] = np.sum(TotalEmissions4VRU_rate, axis=0)

print("Inventory Calculation for Flares")
# Remove rows of which the column "Unit ID" has a missing value
FlaresDF = FlaresDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
FlaresDF = FlaresDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for the tanks. N and mc captures the number of FlaresDF per facility and mc runs, respectively
SimulatedTotalEmissions4FlaresDF = np.zeros((len(FlaresDF), mc))
SimulatedTotalEmissions4FlaresDF_rate = np.zeros((len(FlaresDF), mc))
# Loop through each tank battery to calculate the annual emissions
for i, fl_row in FlaresDF.iterrows():
    # Define a matrix of size 3 x mc to be used to store all emissions for each stage of seperation.
    TotalEmissions4FlaresDF = np.zeros((4, mc))
    # Define the variables
    fl_ID = fl_row["Unit ID"]
    fl_component_leak_survey_freq = int(fl_row["Component Leak Survey Frequency [days]"])
    fl_component_count = int(fl_row["Component Count"])
    fl_component_pLeak = float(fl_row["Component pLeak"])

    # The probability of a flare transitioning from the operating state to the malfunction state
    fl_malfunction = float(fl_row["pMalfunction"])
    # The minimum duration for which a flare remains in the malfunction state.
    fl_malfunction_dur_min = int(fl_row["Malfunction Duration min [days]"])
    # The maximum duration for which a flare remains in the malfunction state.
    fl_malfunction_dur_max = int(fl_row["Malfunction Duration min [days]"])
    # Flare’s destruction efficiency when in malfunction state.
    fl_malfunction_dest_eff = float(fl_row["Malfunction Destruction Efficiency"])

    # This field represents the probability of a flare transitioning from the operating state to the unlit state (pUnlit = 1 - pMalfunction).
    fl_pUnlit = float(fl_row["pUnlit"])
    # The minimum duration for which a flare remains in the unlit state.
    fl_Unlit_dur_min = int(fl_row["Unlit Duration min [days]"])
    # The maximum duration for which a flare remains in the unlit state.
    fl_Unlit_dur_max = int(fl_row["Unlit Duration max [days]"])
    # Flare’s destruction efficiency when in unlit state.
    fl_Unlit_eff = float(fl_row["Unlit Destruction Efficiency"])

    # The minimum duration for which a flare remains in the operating state.
    fl_op_dur_min = int(fl_row["Operating Duration min [days]"])
    # The maximum duration for which a flare remains in the operating state.
    fl_op_dur_max = int(fl_row["Operating Duration max [days]"])
    # Flare’s destruction efficiency when in operating state.
    fl_op_dest_eff = float(fl_row["Operating Destruction Efficiency"])
    fl_factor_tag = fl_row["Factor Tag"]
    leak_GC = GC_Dict[fl_row[str("Leak GC Name")]]

    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4Flares = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "Flares") & (FactorsDF["factorTag"] == fl_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["Flare_component_leak"]
    # Define a matrix of size 3 x mc to be used to store all failure modes per flare.
    TotalEmissions4Flares = np.zeros((len(emitterModelFactorTag) + 2, mc))
    TotalEmissions4Flares_rate = np.zeros((len(emitterModelFactorTag) + 2, mc))

    for idx, emitterTag in enumerate(emitterModelFactorTag):
        # Get the dataframe for "Flare_component_leak"
        DataFrame4ThisEmitterTag = Factors4Flares.loc[Factors4Flares["emitterModelFactorTag"] == "Flare_component_leak"]
        # Extract the paths to the emissions factor and activity factor if available
        pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
        # Modify and read the emission factors defined by the path
        pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
        EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])

        if emitterTag == "Flare_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Field",
                                                                   FieldRowValue="EmissionFactor",
                                                                   ValueColumnName="Value",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=fl_component_count,
                                                                                                  nPc=fl_component_count,
                                                                                                  pLeak=fl_component_pLeak,
                                                                                                  emissionFactors="EmissionFactor",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = fl_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=fl_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate for one continuous well components (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4Flares[idx, :] = annualTotalemissions
            TotalEmissions4Flares_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Flare"],
                                        "Emission Category": ["Flare Component Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

    # TODO: Might not evaluate emissions due to different emission states of Flares
    # Evaluate emissions due to flare operation
    if fl_ID == "Flare_1": # Handles gas when the VRU is down (i.e., all gases produced from stage 3 of seperation)
        producedGas = np.sum(producedGasDF_cond["whole_gas_produced_Stage3"])
        operationalFactor = 0.1 # The VRU operates 90% of the time
        # TODO: How do we know when the VRU is down for Flare_1 to be operational?
    else: # Handles headspace gas from tanks (all gas from condensates and water)
        producedGas = np.sum(producedGasDF_cond["whole_gas_produced_Tank"]) + np.sum(producedGasDF_wat["whole_gas_produced_Tank (from Stage 1)"]) + np.sum(producedGasDF_wat["whole_gas_produced_Tank (from Stage 2)"])
        operationalFactor = 1
        # Calculate emission rate at each state
    malfunction_emissionrate = producedGas * float(1 - fl_malfunction_dest_eff)
    unlit_emissionrate = producedGas * float(1 - fl_Unlit_eff)
    operating_emissionrate = producedGas * float(1 - fl_op_dest_eff)
    # To evaluate duration of emissions for each state, define the transition matrix
    # ************ Operating |   Malfunction   |   Unlit ***
    # Operating        0     | fl_malfunction  |  fl_pUnlit
    # Malfunction      1     |         0       |     0
    # Unlit            1     |         0       |     0
    TranMatrix = np.array([[0, fl_malfunction, fl_pUnlit], [1, 0, 0], [1, 0, 0]])
    stableStates = stablePopulationMarkovTransitionMat(transitionMatrix=TranMatrix, tolerance=1e-20) # The steady-state probabilities for each state.
    overallDur = operationalFactor * overallDuration * AnnualTimeConversionDict["d"] # Since gas production is per day
    MTTR_op = np.mean([fl_op_dur_min, fl_op_dur_max]) * AnnualTimeConversionDict["d"] * stableStates[0]
    MTTR_mal = np.mean([fl_malfunction_dur_min, fl_malfunction_dur_max]) * AnnualTimeConversionDict["d"] * stableStates[1]
    MTTR_unlit = np.mean([fl_Unlit_dur_min, fl_Unlit_dur_max]) * AnnualTimeConversionDict["d"] * stableStates[2]
    FlareStatesEmissions = leak_GC * ((malfunction_emissionrate * MTTR_mal) + (unlit_emissionrate * MTTR_unlit) + (operating_emissionrate * MTTR_op))

    FlareStatesEmissions_rate = leak_GC * ((malfunction_emissionrate/24) + (unlit_emissionrate/24) + (operating_emissionrate/24))
    TotalEmissions4Flares[1, :] = np.full((1, mc), FlareStatesEmissions)
    TotalEmissions4Flares_rate[1, :] = np.full((1, mc), FlareStatesEmissions_rate)

    # Append emissions data to defined dataframe
    EmissionsDF = pd.DataFrame({"Equipment": ["Flare"],
                                "Emission Category": ["Flared Gas Operating"],
                                "Emission Rate (mean)": [leak_GC * operating_emissionrate/24],
                                "Emission Rate (lower)": [leak_GC * operating_emissionrate/24],
                                "Emission Rate (upper)": [leak_GC * operating_emissionrate/24],
                                "MTTR (s)": [MTTR_op],
                                "MTBF (s)": None,
                                "Total Duration (s)": None})
    MasterDF = pd.concat([MasterDF, EmissionsDF])
    MasterDF = MasterDF.reset_index(drop=True)

    # Append emissions data to defined dataframe
    EmissionsDF = pd.DataFrame({"Equipment": ["Flare"],
                                "Emission Category": ["Flared Gas Malfunction"],
                                "Emission Rate (mean)": [leak_GC * malfunction_emissionrate/24],
                                "Emission Rate (lower)": [leak_GC * malfunction_emissionrate/24],
                                "Emission Rate (upper)": [leak_GC * malfunction_emissionrate/24],
                                "MTTR (s)": [MTTR_mal * 86400],
                                "MTBF (s)": None,
                                "Total Duration (s)": None})
    MasterDF = pd.concat([MasterDF, EmissionsDF])
    MasterDF = MasterDF.reset_index(drop=True)

    # Append emissions data to defined dataframe
    EmissionsDF = pd.DataFrame({"Equipment": ["Flare"],
                                "Emission Category": ["Unflared Gas from Flare"],
                                "Emission Rate (mean)": [leak_GC * unlit_emissionrate/24],
                                "Emission Rate (lower)": [leak_GC * unlit_emissionrate/24],
                                "Emission Rate (upper)": [leak_GC * unlit_emissionrate/24],
                                "MTBF (s)": None,
                                "MTTR (s)": [MTTR_unlit * 86400],
                                "Total Duration (s)": None})
    MasterDF = pd.concat([MasterDF, EmissionsDF])
    MasterDF = MasterDF.reset_index(drop=True)

    # Sum all emissions from this stage and append to the SimulatedTotalEmissions4FlaresDF
    SimulatedTotalEmissions4FlaresDF[i, :] = np.sum(TotalEmissions4Flares, axis=0)
    SimulatedTotalEmissions4FlaresDF_rate[i, :] = np.sum(TotalEmissions4Flares_rate, axis=0)

print("Inventory Calculation for Compressors - Gaslift")
# Remove rows of which the column "Unit ID" has a missing value
GasLiftDF = GasLiftDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
GasLiftDF = GasLiftDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for the tanks. N and mc captures the number of FlaresDF per facility and mc runs, respectively
SimulatedTotalEmissions4GasLiftDF = np.zeros((len(GasLiftDF), mc))
SimulatedTotalEmissions4GasLiftDF_rate = np.zeros((len(GasLiftDF), mc))
# Loop through each tank battery to calculate the annual emissions
for i, gl_row in GasLiftDF.iterrows():
    # Define the variables
    GL_ID = gl_row["Unit ID"]
    # The frequency of compressor component leak survey.
    GL_component_leak_survey_freq = int(gl_row["Component Leak Survey Frequency [days]"])
    # Number of all compressor components that can leak
    GL_component_count = int(gl_row["Component Count"])
    # The probability of detecting a leaking component in the compressor at any given time.
    GL_component_pLeak = float(gl_row["Component pLeak"])

    # Compressor seal type. For reciprocating compressors, the seal type should always be ”Rod Packing”. For
    # centrifugal compressors it could be either ”Wet” or ”Dry”.
    GL_seal_type = gl_row["Seal Type [Dry, Wet, Rod Packing]"]
    # Compressor rated power.
    GL_compressor_pow = int(gl_row["Compressor Power [kW]"])
    # Compressor driver type. Turbine, 2-stroke lean burn (2SLB), 4-stroke lean burn (4SLB), 4-stroke rich burn
    # (4SRB), or Electric.
    GL_driver_type = gl_row["Driver Type [Turbine, 4SLB, 2SLB, 4SRB, Electric]"]

    # Compressor’s driver efficiency.
    GL_engine_eff = float(gl_row["Engine Efficiency"])
    # Compressor's efficiency
    GL_compressor_eff = float(gl_row["Compressor Efficiency"])

    # Specifies a tag that links to a file containing the driver-specific destruction efficiency.
    GL_exhaust_factors = gl_row["Exhaust Factors"]
    GL_compressor_type = gl_row["Compressor Type [Centrifugal, Reciprocating, Other]"]
    GL_average_loading = float(gl_row["Average Loading"])
    GL_std_loading = float(gl_row["Std Loading"])

    # The fraction of the total simulation time during which the compressor is actively in operation.
    GL_op_frac = float(gl_row["Operating Fraction"])
    # The model for a compressor includes five states: start, Operating (OP), non-operating pressurized
    # (NOP), blowdown, and non-operating depressurized (NOD). This field represents the
    # fraction of time when the compressor is not in operation and does not undergo a blowdown
    # process NOP, compared to the combined duration of the NOP and NOD states.
    GL_nop_frac = float(gl_row["NOP Fraction of NOP/NOD"])
    # Minimum duration during which the compressor remains in Operating state before switching
    # to non-operating states.
    GL_dur_min = int(gl_row["Total Duration Lower Limit [hours]"])
    # Minimum duration during which the compressor remains in Operating state before switching
    # to non-operating states.
    GL_dur_max = int(gl_row["Total Duration Upper Limit [hours]"])

    # Compressor starter type. The primary function of a starter is to safely and effectively initiate the compressor’s operation.
    GL_starter_type = gl_row["Starter Type [Gas, Electric, Air]"]
    # Emission duration during a stater event.
    GL_starter_event_ed = int(gl_row["Starter Event Emission Duration [s]"])
    # Whole gas emission volume during a starter event. 0 (for electric or air starters).
    GL_starter_event_emv = int(gl_row["Starter Event Emission Volume [SCF]"])

    # Duration of a blowdown event.
    GL_blowdown_ed = int(gl_row["Blowdown Event Duration [s]"])
    # Volume of whole gas emitted during a blowdown event.
    GL_blowdown_emv = int(gl_row["Blowdown Event Emission Volume [SCF]"])
    # Number of blowdown vents.
    GL_blowdown_vent_count = int(gl_row["Blowdown Vent Component Count"])
    # Minimum duration to repair a blowdown vent component leak.
    GL_blowdown_vent_MTTR_min = int(gl_row["Blowdown Vent MTTRMin [days]"])
    # Maximum duration to repair a blowdown vent component leak.
    GL_blowdown_vent_MTTR_max = int(gl_row["Blowdown Vent MTTRMax [days]"])
    # The probability of detecting a leaking component in the blowdown vents at any given time.
    GL_blowdown_vent_pLeak = float(gl_row["Blowdown Vent pLeak"])

    # Number of single-unit vent components that can leak.
    GL_common_su_vent_count = int(gl_row["Common Single-Unit Vent Component Count"])
    # The minimum duration required to repair a common single-unit vent component that is leaking.
    GL_common_su_vent_MTTR_min = int(gl_row["Common Single-Unit Vent MTTR Min [days]"])
    # The maximum duration required to repair a common single-unit vent component that is leaking.
    GL_common_su_vent_MTTR_max = int(gl_row["Common Single-Unit Vent MTTR Max [days]"])
    # The probability of detecting a leaking component in the common single-unit vent at any given time.
    GL_common_su_pLeak = float(gl_row["Common Single-Unit Vent pLeak"])

    # Number of seal vent components that can leak.
    GL_seal_vent_count = int(gl_row["Seal Vent Component Count"])
    # The minimum duration for repairing a seal vent leak.
    GL_seal_vent_MTTR_min = int(gl_row["Seal Vent MTTR Min [days]"])
    # The maximum duration for repairing a seal vent leak.
    GL_seal_vent_MTTR_max = int(gl_row["Seal Vent MTTR Max [days]"])
    # The probability of detecting a leaking component in the seal vent at any given time.
    GL_seal_vent_pLeak = float(gl_row["Seal Vent pLeak"])

    # Number of seal vents that can cause large emissions.
    GL_seal_LE_vent_count = int(gl_row["Seal Vent(Large Emitter) Component Count"])
    # The minimum duration for repairing a large emitter seal vent leak.
    GL_seal_LE_vent_MTTR_min = int(gl_row["Seal Vent(Large Emitter) MTTR Min [days]"])
    # The maximum duration for repairing a large emitter seal vent leak
    GL_seal_LE_vent_MTTR_max = int(gl_row["Seal Vent(Large Emitter) MTTR Max [days]"])
    # The probability of detecting a large emitter component in the large emitter seal vent at any given time.
    GL_seal_LE_vent_pLeak = float(gl_row["Seal Vent(Large Emitter) pLeak"])

    # Number of compressor starter vent components that can leak.
    GL_comp_starter_vent_count = int(gl_row["Compressor Starter Vent Component Count"])
    # The minimum duration for repairing a compressor starter vent leak.
    GL_comp_starter_vent_MTTR_min = int(gl_row["Compressor Starter Vent MTTR Min [days]"])
    # The maximum duration for repairing a compressor starter vent leak.
    GL_comp_starter_vent_MTTR_max = int(gl_row["Compressor Starter Vent MTTR Max [days]"])
    # The probability of detecting a leaking component in the starter vent at any given time.
    GL_comp_starter_vent_pLeak = float(gl_row["Compressor Starter Vent pLeak"])

    # Number of single-unit vent components that can leak.
    GL_common_su_LE_vent_count = int(gl_row["Common Single-unit Vent(Large Emitter) Component Count"])
    # The minimum duration required to repair a common single-unit vent component that is leaking.
    GL_common_su_LE_vent_MTTR_min = int(gl_row["Common Single-unit Vent(Large Emitter) MTTR Min [days]"])
    # The maximum duration required to repair a common single-unit vent component that is leaking.
    GL_common_su_LE_vent_MTTR_max = int(gl_row["Common Single-unit Vent(Large Emitter) MTTR Max [days]"])
    # The probability of detecting a leaking component in the common single-unit vent at any given time.
    GL_common_su_LE_pLeak = float(gl_row["Common Single-unit Vent(Large Emitter) pLeak"])
    GL_factor_tag = gl_row["Factor Tag"]
    leak_GC = GC_Dict[gl_row[str("Leak GC Name")]]

    # Emission factor for combustion slip
    EF_slip = 0.24 # in scf CH4/hp-h according to GHGI where 1hp = 0.7457 kW and 1 h = 1/24 day
    #gas_comp = 0.0136884425333462 # kg Methane/ scf whole gas
    dest_eff = 0.962 # Obtained from the exhaust factor file: DestEffAll4SLB

    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4GasLift = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "Compressors") & (FactorsDF["factorTag"] == GL_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["Comp_component_leak", "Comp_blowdown", "Comp_single_unit_vent_leak",
                             "Rod_packing_large_emitter", "Comp_starter_vent_leak",
                             "Comp_single_unit_vent_large_emitter", "Rod_packing"]
    # Define a matrix of size 3 x mc to be used to store all emissions for each stage of seperation.
    TotalEmissions4GasLiftDF = np.zeros((len(emitterModelFactorTag) + 2, mc))
    TotalEmissions4GasLiftDF_rate = np.zeros((len(emitterModelFactorTag) + 2, mc))

    # TODO: Evaluate the state transition matrix of the compressor so to compute the total annual emissions due to blowdown events

    # To evaluate duration of emissions for each state, define the transition matrix
    # ************ Operating |        NOP      |   NOD ***
    # Operating        0     |   VRU_nop_frac  |  1 - VRU_nop_frac
    # NOP              1     |         0       |     0
    # NOD              1     |         0       |     0
    TranMatrix = np.array([[0, GL_nop_frac, 1 - GL_nop_frac], [1, 0, 0], [1, 0, 0]])
    stableStates = stablePopulationMarkovTransitionMat(transitionMatrix=TranMatrix, tolerance=1e-20)  # The steady-state probabilities for each state.
    days_in_state_op = (0.5 * (GL_dur_max + GL_dur_min)/24) * stableStates[0]
    days_in_state_nop = 2 * stableStates[1]  # Assuming the compressor stays on average 2 days in NOP
    days_in_state_nod = 2 * stableStates[2]  # Assuming the compressor stays on average 2 days in NOD
    nos_of_BE = (days_in_state_nod / (days_in_state_op + days_in_state_nop + days_in_state_nod)) * overallDuration / 2  # nos of blowdown events assuming NOD duration of 2 days (from MAES)
    Total_BE_emission = GL_blowdown_emv * nos_of_BE

    # TODO: Evaluate emissions due to combustion slip
    array_of_comp_load = sampleFromNormalDist(mu=GL_average_loading, std_dev=GL_std_loading, Nc=1, mc=mc)
    # Calculation logic:
    # Useful power produced by the compressor engine (W) = rated power * loading factor
    # Energy input into the engine (Q) = W/engine_eff
    # Given that combustion slip emission factor is in scf CH4/hp-h, inorder to convert to scf CH4/kW.day
    # Convert to scf whole gas/kW.day, multiply by gas composition for stage 3 seperation (kg Methane/ scf whole gas) and 1 kg methane to 49.32 scf methane
    #Compressor_slip_rate = GL_compressor_pow * (1/GL_engine_eff) * array_of_comp_load * EF_slip * (24/0.7457) * (1/(leak_GC * 49.32)) * (1 - dest_eff)

    Compressor_slip_rate = GL_compressor_pow * (1 / GL_engine_eff) * array_of_comp_load * EF_slip * (24 / 0.7457) * (1 - dest_eff)
    #Total_Annual_Emission_Duration_op = total_MTTRs_within_T(T=overallDuration, MTTR=days_in_state_op, MTBF=days_in_state_nop + days_in_state_nod)
    Compressors_slip = days_in_state_op * Compressor_slip_rate
    #Compressors_slip = Total_Annual_Emission_Duration_op * Compressor_slip_rate
    TotalEmissions4GasLiftDF[1, :] = np.sum(Compressors_slip, axis=0)
    TotalEmissions4GasLiftDF_rate[1, :] = np.sum(Compressor_slip_rate/24, axis=0)

    # Append emissions data to defined dataframe
    Stats = evaluate_ci(data=Compressor_slip_rate)
    EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                "Emission Category": ["Driver Exhaust"],
                                "Emission Rate (mean)": [Stats[0] / 24],
                                "Emission Rate (lower)": [Stats[1] / 24],
                                "Emission Rate (upper)": [Stats[2] / 24],
                                "MTBF (s)": None,
                                "MTTR (s)": [days_in_state_op * 86400],
                                "Total Duration (s)": None})
    MasterDF = pd.concat([MasterDF, EmissionsDF])
    MasterDF = MasterDF.reset_index(drop=True)

    # Loop through the emitters
    for idx, emitterTag in enumerate(emitterModelFactorTag):
        if emitterTag == "Rod_packing":
            pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/Midstream/GEFCombinedMidstream/EmissionsData/GEFC_EF_Compressor Rod Packing Vent.csv"
            # Modify and read the emission factors defined by the path
            pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
            EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        else:
            # Get the dataframe for this emitterTag
            DataFrame4ThisEmitterTag = Factors4GasLift.loc[Factors4GasLift["emitterModelFactorTag"] == emitterTag]
            # Extract the paths to the emissions factor and activity factor if available
            pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
            # Modify and read the emission factors defined by the path
            pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
            EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
            pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])
        if emitterTag == "Comp_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_component_count,
                                                                                                  nPc=GL_component_count,
                                                                                                  pLeak=GL_component_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = GL_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=GL_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx+2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Component Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Comp_blowdown":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_blowdown_vent_count,
                                                                                                  nPc=GL_blowdown_vent_count,
                                                                                                  pLeak=GL_blowdown_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            AnnualTimeConversionDict = {"s": 86400, "min": 1440, "d": 1, "wk": 1 / 7, "y": 1 / 365}  # conversion of time units in terms of days
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = GL_blowdown_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = GL_blowdown_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - GL_blowdown_vent_pLeak) / GL_blowdown_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx + 2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Blowdown Vent Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)


        elif emitterTag == "Comp_single_unit_vent_leak":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_common_su_vent_count,
                                                                                                  nPc=GL_common_su_vent_count,
                                                                                                  pLeak=GL_common_su_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = GL_common_su_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = GL_common_su_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - GL_common_su_pLeak) / GL_common_su_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx+2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Single-Unit Vent Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Rod_packing":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_seal_vent_count,
                                                                                                  nPc=GL_seal_vent_count,
                                                                                                  pLeak=GL_seal_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = GL_seal_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = GL_seal_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - GL_seal_vent_pLeak) / GL_seal_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx+2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Rod Packing Vent"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)


        elif emitterTag == "Rod_packing_large_emitter":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="mu", ValueColumnName="Lognormal",
                                                                   ValueRowValue="sigma", Units="Units",
                                                                   TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_seal_LE_vent_count,
                                                                                                  nPc=GL_seal_LE_vent_count,
                                                                                                  pLeak=GL_seal_LE_vent_pLeak,
                                                                                                  emissionFactors="mu",
                                                                                                  DistributionType="Lognormal",
                                                                                                  probability="sigma",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = GL_seal_LE_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = GL_seal_LE_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - GL_seal_LE_vent_pLeak) / GL_seal_LE_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx+2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Rod Packing Large Emitter"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Comp_starter_vent_leak":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="EmissionRate",
                                                                   ValueColumnName="Histogram",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_comp_starter_vent_count,
                                                                                                  nPc=GL_comp_starter_vent_count,
                                                                                                  pLeak=GL_comp_starter_vent_pLeak,
                                                                                                  emissionFactors="EmissionRate",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = GL_comp_starter_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = GL_comp_starter_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - GL_comp_starter_vent_pLeak) / GL_comp_starter_vent_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx+2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compressor Starter Vent Leak"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

        elif emitterTag == "Comp_single_unit_vent_large_emitter":
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF,
                                                                   FieldColumnName="Distribution Type",
                                                                   FieldRowValue="mu", ValueColumnName="Lognormal",
                                                                   ValueRowValue="sigma", Units="Units",
                                                                   TimeBasis="Time Basis")

            # Using Monte-Carlo Simulation, calculate the total emission rate for component count (Nc) and component pLeak (pLeak)
            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=GL_common_su_LE_vent_count,
                                                                                                  nPc=GL_common_su_LE_vent_count,
                                                                                                  pLeak=GL_common_su_LE_pLeak,
                                                                                                  emissionFactors="mu",
                                                                                                  DistributionType="Lognormal",
                                                                                                  probability="sigma",
                                                                                                  confidence=0.95)

            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            AnnualTimeConversionDict = {"s": 86400, "min": 1440, "d": 1, "wk": 1 / 7, "y": 1 / 365}  # conversion of time units in terms of days
            overallDur = GL_op_frac * overallDuration * AnnualTimeConversionDict[str(timeUnit)] # Account for the fraction of time during which the VRU was operating
            MTTR_min = GL_common_su_LE_vent_MTTR_min * AnnualTimeConversionDict[str(timeUnit)]
            MTTR_max = GL_common_su_LE_vent_MTTR_max * AnnualTimeConversionDict[str(timeUnit)]
            MTTR = np.mean([MTTR_min, MTTR_max])
            MTBF = MTTR * (1 - GL_common_su_LE_pLeak) / GL_common_su_LE_pLeak
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4GasLiftDF[idx+2, :] = annualTotalemissions
            TotalEmissions4GasLiftDF_rate[idx + 2, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Compressor"],
                                        "Emission Category": ["Compresor Single-Unit Vent Large Emitter"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

    # Sum all emissions from VRUS
    SimulatedTotalEmissions4GasLiftDF[i, :] = np.sum(TotalEmissions4GasLiftDF, axis=0)
    SimulatedTotalEmissions4GasLiftDF_rate[i, :] = np.sum(TotalEmissions4GasLiftDF_rate, axis=0)

print("Inventory Calculation for Other Sources")
# Remove rows of which the column "Unit ID" has a missing value
OtherDF = OtherDF.dropna(axis=0, how='any', subset=["Unit ID"], inplace=False)
OtherDF = OtherDF.reset_index(drop=True)
# Define a matrix of size N x mc to be used to store total emissions for each continuous well. N and mc captures the number of wells per facility and mc runs, respectively
SimulatedTotalEmissions4OtherDF = np.zeros((len(OtherDF), mc))  # Total emissions for all continuous wells (kg)
SimulatedTotalEmissions4OtherDF_rate = np.zeros((len(OtherDF), mc))  # Total emission rate for all continuous wells (kg/hr)
# Loop through each continuous well to calculate the annual emissions
for i, ow_row in OtherDF.iterrows():
    # Define a matrix of size 3 x mc to be used to continuous wells.
    TotalEmissions4OtherDF = np.zeros((3, mc))
    TotalEmissions4OtherDF_rate = np.zeros((3, mc))
    other_ID = ow_row["Unit ID"]
    other_component_leak_survey_freq = int(ow_row["Component Leak Survey Frequency [days]"])
    other_component_count = int(ow_row["Component Count"])
    other_component_pLeak = float(ow_row["Component pLeak"])
    other_factor_tag = ow_row["Factor Tag"]
    leak_GC = GC_Dict[ow_row[str("Leak GC Name")]]
    # Filter FactorsDF by factorTag and MajorEquipment to narrow down the emission factor directory to use for the analysis
    Factors4ContinuousWells = FactorsDF.loc[(FactorsDF["MajorEquipment"] == "YardPiping") & (FactorsDF["factorTag"] == other_factor_tag)]
    # Define all emitter tags for this equipment type
    emitterModelFactorTag = ["YP_component_leak"]
    for idx, emitterTag in enumerate(emitterModelFactorTag):
        # Get the dataframe for this emitterTag
        DataFrame4ThisEmitterTag = Factors4ContinuousWells.loc[Factors4ContinuousWells["emitterModelFactorTag"] == emitterTag]
        # Extract the paths to the emissions factor and activity factor if available
        pathToEmissionFactors = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "emissionDriver"])
        # Modify and read the emission factors defined by the path
        pathToEmissionFactors = pathlib.PurePath(rootpath, pathToEmissionFactors.replace("/", "\\"))
        EmissionFactorsDF = selectfiletype(dataFilePath=pathToEmissionFactors, opExt=pathlib.Path(pathToEmissionFactors).suffix)
        pathToActivityDistribution = "Final Project/Data/Inventory Data/Curated Data/" + str(DataFrame4ThisEmitterTag.loc[DataFrame4ThisEmitterTag.index[0], "activityDistribution"])

        if emitterTag == "YP_component_leak":  # To calculate for component leaks
            # Extract the emission factors
            factor_DF, rateUnit, timeUnit = extractDatafromDrivers(DF=EmissionFactorsDF, FieldColumnName="Field",
                                                                   FieldRowValue="EmissionFactor",
                                                                   ValueColumnName="Value",
                                                                   ValueRowValue="Probability",
                                                                   Units="Units", TimeBasis="Time Basis")

            Totalemissions, mean, lower_b, upper_b = TotalEmissionsPerSurveyUsingPLeakandBinomial(DF=factor_DF, mc=mc,
                                                                                                  oPc=other_component_count,
                                                                                                  nPc=other_component_count,
                                                                                                  pLeak=other_component_pLeak,
                                                                                                  emissionFactors="EmissionFactor",
                                                                                                  probability="Probability",
                                                                                                  confidence=0.95)


            # Evaluate the duration of emissions for the component leak (Using Ergodicity)
            ObservationTime = other_component_leak_survey_freq * AnnualTimeConversionDict[str(timeUnit)]
            overallDur = overallDuration * AnnualTimeConversionDict[str(timeUnit)]
            MTBF, MTTR = calculate_MTBF_MTTR(pLeak=other_component_pLeak, T=ObservationTime)
            Total_Annual_Emission_Duration = total_MTTRs_within_T(T=overallDur, MTTR=MTTR, MTBF=MTBF)
            # Obtain the annual emission rate for one continuous well components (Activity Count * Duration * Emission Factor) and append to master dataframe
            annualTotalemissions = leak_GC * Totalemissions * Total_Annual_Emission_Duration
            TotalEmissions4OtherDF[idx, :] = annualTotalemissions
            # Total emission rate
            TotalEmissions4OtherDF_rate[idx, :] = leak_GC * Totalemissions * 3600

            # Append emissions data to defined dataframe
            EmissionsDF = pd.DataFrame({"Equipment": ["Misc"],
                                        "Emission Category": ["Leaks On Misc Equipment On Wellpad"],
                                        "Emission Rate (mean)": [mean * leak_GC * 3600],
                                        "Emission Rate (lower)": [lower_b * leak_GC * 3600],
                                        "Emission Rate (upper)": [upper_b * leak_GC * 3600],
                                        "MTTR (s)": [overallDur if MTTR > overallDur else MTTR],
                                        "MTBF (s)": [MTBF],
                                        "Total Duration (s)": Total_Annual_Emission_Duration})
            MasterDF = pd.concat([MasterDF, EmissionsDF])
            MasterDF = MasterDF.reset_index(drop=True)

    SimulatedTotalEmissions4OtherDF[i, :] = np.sum(TotalEmissions4OtherDF, axis=0)
    SimulatedTotalEmissions4OtherDF_rate[i, :] = np.sum(TotalEmissions4OtherDF_rate, axis=0)


print("Summarize emissions for facility, set factor 1 for a facility, set 100 for all facilities")

# Total emissions from wells (kg methane)
mean_wells, lower_wells, upper_wells = concatenate_and_sum(arrays=[SimulatedTotalEmissions4ContinuousWells],
                                                           confidence=0.95, factor=1)
# Total emissions from separators (kg methane)
mean_sep, lower_sep, upper_sep = concatenate_and_sum(arrays=[SimulatedTotalEmissions4ContinuousSep],
                                                     confidence=0.95, factor=1)
# Total emissions from tank batteries (kg methane)
mean_tank, lower_tank, upper_tank = concatenate_and_sum(arrays=[SimulatedTotalEmissions4TankBatteryDF],
                                                        confidence=0.95, factor=1)
# Total emissions from flares (kg methane)
mean_flare, lower_flare, upper_flare = concatenate_and_sum(arrays=[SimulatedTotalEmissions4FlaresDF],
                                                           confidence=0.95, factor=1)
# Total emissions from gaslifts (kg methane)
mean_gaslift, lower_gaslift, upper_gaslift = concatenate_and_sum(arrays=[SimulatedTotalEmissions4GasLiftDF],
                                                                 confidence=0.95, factor=1)
# Total emissions from VRUs (kg methane)
mean_vru, lower_vru, upper_vru = concatenate_and_sum(arrays=[SimulatedTotalEmissions4VRUsDF],
                                                     confidence=0.95, factor=1)

# Total emissions from compressors (kg Methane)
mean_comp, lower_comp, upper_comp = concatenate_and_sum(arrays=[SimulatedTotalEmissions4VRUsDF,
                                                                SimulatedTotalEmissions4GasLiftDF],
                                                        confidence=0.95, factor=1)

# Total emissions from other (kg methane)
mean_other, lower_other, upper_other = concatenate_and_sum(arrays=[SimulatedTotalEmissions4OtherDF],
                                                           confidence=0.95, factor=1)
# Total emissions from 1 facility (kg methane)
mean_total, lower_total, upper_total = concatenate_and_sum(arrays=[SimulatedTotalEmissions4ContinuousWells,
                                                                   SimulatedTotalEmissions4ContinuousSep,
                                                                   SimulatedTotalEmissions4TankBatteryDF,
                                                                   SimulatedTotalEmissions4FlaresDF,
                                                                   SimulatedTotalEmissions4GasLiftDF,
                                                                   SimulatedTotalEmissions4OtherDF,
                                                                   SimulatedTotalEmissions4VRUsDF],
                                                           confidence=0.95, factor=1)

# Total emissions from wells (kg/h methane)
r_mean_wells, r_lower_wells, r_upper_wells = concatenate_and_sum(arrays=[SimulatedTotalEmissions4ContinuousWells_rate],
                                                                 confidence=0.95, factor=1)
# Total emissions from separators (kg/h methane)
r_mean_sep, r_lower_sep, r_upper_sep = concatenate_and_sum(arrays=[SimulatedTotalEmissions4ContinuousSep_rate],
                                                           confidence=0.95, factor=1)
# Total emissions from tank batteries (kg/h methane)
r_mean_tank, r_lower_tank, r_upper_tank = concatenate_and_sum(arrays=[SimulatedTotalEmissions4TankBatteryDF_rate],
                                                              confidence=0.95, factor=1)
# Total emissions from flares (kg/h methane)
r_mean_flare, r_lower_flare, r_upper_flare = concatenate_and_sum(arrays=[SimulatedTotalEmissions4FlaresDF_rate],
                                                                   confidence=0.95, factor=1)
# Total emissions from gaslifts (kg/h methane)
r_mean_gaslift, r_lower_gaslift, r_upper_gaslift = concatenate_and_sum(arrays=[SimulatedTotalEmissions4GasLiftDF_rate],
                                                                       confidence=0.95, factor=1)
# Total emissions from VRUs (kg/h methane)
r_mean_vru, r_lower_vru, r_upper_vru = concatenate_and_sum(arrays=[SimulatedTotalEmissions4VRUsDF_rate],
                                                           confidence=0.95, factor=1)
# Total emissions from compressors (kg/h Methane)
r_mean_comp, r_lower_comp, r_upper_comp = concatenate_and_sum(arrays=[SimulatedTotalEmissions4VRUsDF_rate,
                                                                      SimulatedTotalEmissions4GasLiftDF_rate],
                                                              confidence=0.95, factor=1)
# Total emissions from other (kg/h methane)
r_mean_other, r_lower_other, r_upper_other = concatenate_and_sum(arrays=[SimulatedTotalEmissions4OtherDF_rate],
                                                                 confidence=0.95, factor=1)
# Total emissions from 1 facility (kg/h methane)
r_mean_total, r_lower_total, r_upper_total = concatenate_and_sum(arrays=[SimulatedTotalEmissions4ContinuousWells_rate,
                                                                         SimulatedTotalEmissions4ContinuousSep_rate,
                                                                         SimulatedTotalEmissions4TankBatteryDF_rate,
                                                                         SimulatedTotalEmissions4FlaresDF_rate,
                                                                         SimulatedTotalEmissions4GasLiftDF_rate,
                                                                         SimulatedTotalEmissions4OtherDF_rate,
                                                                         SimulatedTotalEmissions4VRUsDF_rate],
                                                                        confidence=0.95, factor=1)

print("Measurement Informed Inventory")
# Mapping Dictionary
Map_Dict = {"Wellhead Component Leak": "Wellhead Component Leak",
            "Separator Component Leak": "Separator Component Leak",
            "Tank Battery Component Leak": "Tank Battery Component Leak",
            "Flared Gas Malfunction": "Flared Gas Malfunction",
            "Flare Component Leak": "Flare Component Leak",
            "Driver Exhaust": "Driver Exhaust",
            "Flared Gas Operating": "Flared Gas Operating",
            "Unflared Gas from Flare": "Unflared Gas from Flare",
            "Compressor Component Leak": "Compressor Component Leak",
            "Leaks On Misc Equipment On Wellpad": "Leaks On Misc Equipment On Wellpad",
            "Compressor Rod Packing Vent (NOD)": "Compressor Rod Packing Vent",
            "Compressor Rod Packing Vent (OP)": "Compressor Rod Packing Vent",
            "Compressor Blowdown Vent Leak": "Compressor Blowdown Vent Leak",
            "Tank Vents Large Emitter": "Tank Vents Large Emitter",
            "Compressor Single-Unit Vent Leak": "Compressor Single-Unit Vent Leak",
            "Compressor Rod Packing Large Emitter": "Compressor Rod Packing Large Emitter",
            "Compresor Single-Unit Vent Large Emitter": "Compresor Single-Unit Vent Large Emitter"}

map_aerial_dict = {"Wellhead (kg/hr)": "Wellhead", "Separator (kg/hr)": "Separators", "Tank (kg/hr)": "TankBattery",
                   "Flare (kg/hr)": "Flare", "Compressor (kg/hr)": "Compressor", "Misc (kg/hr)": "Misc"}

ReconciledDF = pd.DataFrame()
# Convert times to start times
# For aerial, detection limit is 1kg/h - equipment group level (i.e., wellhead, etc.)
Aerial_DF["Start Time"] = Aerial_DF["Time (s)"].apply(lambda time: timestamp2datetime(timestamp=time))
Aerial_DF["End Time"] = Aerial_DF["Start Time"].apply(lambda time: time + timedelta(minutes=1))
Aerial_DF["Facility number"] = Aerial_DF["Facility number"].apply(lambda ID: int(ID))
Aerial_DF = Aerial_DF.reset_index(drop=True)

# For aerial, detection limit > 0
OGI_DF["Start Time"] = OGI_DF["Time (s)"].apply(lambda time: timestamp2datetime(timestamp=time))
OGI_DF["End Time"] = OGI_DF["Start Time"].apply(lambda time: time + timedelta(minutes=60))
OGI_DF["Facility number"] = OGI_DF["Facility number"].apply(lambda ID: int(ID))
OGI_DF = OGI_DF.reset_index(drop=True)

# For aerial, detection limit is 2kg/h - facility level, i.e., facility 1, 2, etc
Flux_DF["Start Time"] = Flux_DF["Time (s)"].apply(lambda time: timestamp2datetime(timestamp=time))
Flux_DF["End Time"] = Flux_DF["Start Time"].apply(lambda time: time + timedelta(minutes=5))
Flux_DF["Facility number"] = Flux_DF["Facility number"].apply(lambda ID: int(ID))
Flux_DF = Flux_DF.reset_index(drop=True)

"""
*** MII Judgements ***
1. The hint on problem statement says that our calculated inventory does not include large upsets (failures).
If we assume super emitter rates (> 100 kg/h) rates as the threshold, then we should exclude inventory calculations from stuck dump valve and blowdown events.
2. For the entire duration of the OGI survey campaign, for each facility, identified emission emitters were measured during the aerial campaign except emissions due to change in compressor state
*** MII Justifications ***
"""
filteredInventory = MasterDF.loc[~(MasterDF["Emission Category"].isin(["Stuck dump valve", "Blowdown Event"]))]
# Stage 1: Assume all equipment groups were emitting at the time of measurement and calculate inventory
# TODO: Enusre the factor used in the above calculaion is 1 and not 100
inventoryByEquipment = {"Wellhead": {"Mean": r_mean_wells, "Lower_CI": r_lower_wells, "Upper_CI": r_upper_wells},
                        "Separators": {"Mean": r_mean_sep, "Lower_CI": r_lower_sep, "Upper_CI": r_upper_sep},
                        "TankBattery": {"Mean": r_mean_tank, "Lower_CI": r_lower_tank, "Upper_CI": r_upper_tank},
                        "Compressor": {"Mean": r_mean_comp, "Lower_CI": r_lower_comp, "Upper_CI": r_upper_comp},
                        "Flare": {"Mean": r_mean_flare, "Lower_CI": r_lower_flare, "Upper_CI": r_upper_flare},
                        "Misc": {"Mean": r_mean_other, "Lower_CI": r_lower_other, "Upper_CI": r_upper_other}}

well_comp_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Wellhead Component Leak"]
sep_comp_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Separator Component Leak"]
tank_comp_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Tank Battery Component Leak"]
comp_comp_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compressor Component Leak"]
flare_comp_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Flare Component Leak"]
tank_thief_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Tank Thief Hatch"]
tank_thief_large_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Tank Thief Hatch (Large)"]
tank_vents_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Tank Vents Emitter"]
tank_vents_large_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Tank Vents Large Emitter"]
blowdown_event_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Blowdown Event"]
driver_exhaust_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Driver Exhaust"]
comp_blowdown_vent_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compressor Blowdown Vent Leak"]
comp_single_unit_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compressor Single-Unit Vent Leak"]
comp_single_unit_large_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compresor Single-Unit Vent Large Emitter"]
comp_rod_packing_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compressor Rod Packing Vent"]
comp_rod_packing_large_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compressor Rod Packing Large Emitter"]
comp_starter_vent_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Compressor Starter Vent Leak"]
flared_op_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Flared Gas Operating"]
flared_mal_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Flared Gas Malfunction"]
flared_unlit_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Unflared Gas from Flare"]
misc_DF = filteredInventory.loc[filteredInventory["Emission Category"] == "Leaks On Misc Equipment On Wellpad"]

inventoryByEmitterCat = {"Wellhead Component Leak": {"Mean": well_comp_DF["Emission Rate (mean)"].sum(),
                                                     "Lower_CI": well_comp_DF["Emission Rate (lower)"].sum(),
                                                     "Upper_CI": well_comp_DF["Emission Rate (upper)"].sum(),
                                                     "MTTR": well_comp_DF["MTTR (s)"].mean(),
                                                     "MTBF": well_comp_DF["MTBF (s)"].mean()},
                         "Separator Component Leak": {"Mean": sep_comp_DF["Emission Rate (mean)"].sum(),
                                                      "Lower_CI": sep_comp_DF["Emission Rate (lower)"].sum(),
                                                      "Upper_CI": sep_comp_DF["Emission Rate (upper)"].sum(),
                                                      "MTTR": sep_comp_DF["MTTR (s)"].mean(),
                                                      "MTBF": sep_comp_DF["MTBF (s)"].mean()},
                         "Tank Battery Component Leak": {"Mean": tank_comp_DF["Emission Rate (mean)"].sum(),
                                                         "Lower_CI": tank_comp_DF["Emission Rate (lower)"].sum(),
                                                         "Upper_CI": tank_comp_DF["Emission Rate (upper)"].sum(),
                                                         "MTTR": tank_comp_DF["MTTR (s)"].mean(),
                                                         "MTBF": tank_comp_DF["MTBF (s)"].mean()},
                         "Tank Thief Hatch": {"Mean": tank_thief_DF["Emission Rate (mean)"].sum(),
                                              "Lower_CI": tank_thief_DF["Emission Rate (lower)"].sum(),
                                              "Upper_CI": tank_thief_DF["Emission Rate (upper)"].sum(),
                                              "MTTR": tank_thief_DF["MTTR (s)"].mean(),
                                              "MTBF": tank_thief_DF["MTBF (s)"].mean()},
                         "Tank Thief Hatch (Large)": {"Mean": tank_thief_large_DF["Emission Rate (mean)"].sum(),
                                                      "Lower_CI": tank_thief_large_DF["Emission Rate (lower)"].sum(),
                                                      "Upper_CI": tank_thief_large_DF["Emission Rate (upper)"].sum(),
                                                      "MTTR": tank_thief_large_DF["MTTR (s)"].mean(),
                                                      "MTBF": tank_thief_large_DF["MTBF (s)"].mean()},
                         "Tank Vents Emitter": {"Mean": tank_vents_DF["Emission Rate (mean)"].sum(),
                                                "Lower_CI": tank_vents_DF["Emission Rate (lower)"].sum(),
                                                "Upper_CI": tank_vents_DF["Emission Rate (upper)"].sum(),
                                                "MTTR": tank_vents_DF["MTTR (s)"].mean(),
                                                "MTBF": tank_vents_DF["MTBF (s)"].mean()},
                         "Tank Vents Large Emitter": {"Mean": tank_vents_large_DF["Emission Rate (mean)"].sum(),
                                                      "Lower_CI": tank_vents_large_DF["Emission Rate (lower)"].sum(),
                                                      "Upper_CI": tank_vents_large_DF["Emission Rate (upper)"].sum(),
                                                      "MTTR": tank_vents_large_DF["MTTR (s)"].mean(),
                                                      "MTBF": tank_vents_large_DF["MTBF (s)"].mean()},
                         "Compressor Component Leak": {"Mean": comp_comp_DF["Emission Rate (mean)"].sum(),
                                                       "Lower_CI": comp_comp_DF["Emission Rate (lower)"].sum(),
                                                       "Upper_CI": comp_comp_DF["Emission Rate (upper)"].sum(),
                                                       "MTTR": comp_comp_DF["MTTR (s)"].mean(),
                                                       "MTBF": comp_comp_DF["MTBF (s)"].mean()},
                         "Driver Exhaust": {"Mean": driver_exhaust_DF["Emission Rate (mean)"].sum(),
                                            "Lower_CI": driver_exhaust_DF["Emission Rate (lower)"].sum(),
                                            "Upper_CI": driver_exhaust_DF["Emission Rate (upper)"].sum(),
                                            "MTTR": driver_exhaust_DF["MTTR (s)"].mean(),
                                            "MTBF": driver_exhaust_DF["MTBF (s)"].mean()},
                         "Compressor Blowdown Vent Leak": {"Mean": comp_blowdown_vent_DF["Emission Rate (mean)"].sum(),
                                                           "Lower_CI": comp_blowdown_vent_DF["Emission Rate (lower)"].sum(),
                                                           "Upper_CI": comp_blowdown_vent_DF["Emission Rate (upper)"].sum(),
                                                           "MTTR": comp_blowdown_vent_DF["MTTR (s)"].mean(),
                                                           "MTBF": comp_blowdown_vent_DF["MTBF (s)"].mean()},
                         "Compressor Single-Unit Vent Leak": {"Mean": comp_single_unit_DF["Emission Rate (mean)"].sum(),
                                                              "Lower_CI": comp_single_unit_DF["Emission Rate (lower)"].sum(),
                                                              "Upper_CI": comp_single_unit_DF["Emission Rate (upper)"].sum(),
                                                              "MTTR": comp_single_unit_DF["MTTR (s)"].mean(),
                                                              "MTBF": comp_single_unit_DF["MTBF (s)"].mean()},
                         "Compresor Single-Unit Vent Large Emitter": {"Mean": comp_single_unit_large_DF["Emission Rate (mean)"].sum(),
                                                                      "Lower_CI": comp_single_unit_large_DF["Emission Rate (lower)"].sum(),
                                                                      "Upper_CI": comp_single_unit_large_DF["Emission Rate (upper)"].sum(),
                                                                      "MTTR": comp_single_unit_large_DF["MTTR (s)"].mean(),
                                                                      "MTBF": comp_single_unit_large_DF["MTBF (s)"].mean()},
                         "Compressor Rod Packing Vent": {"Mean": comp_rod_packing_DF["Emission Rate (mean)"].sum(),
                                                         "Lower_CI": comp_rod_packing_DF["Emission Rate (lower)"].sum(),
                                                         "Upper_CI": comp_rod_packing_DF["Emission Rate (upper)"].sum(),
                                                         "MTTR": comp_rod_packing_DF["MTTR (s)"].mean(),
                                                         "MTBF": comp_rod_packing_DF["MTBF (s)"].mean()},
                         "Compressor Rod Packing Large Emitter": {"Mean": comp_rod_packing_large_DF["Emission Rate (mean)"].sum(),
                                                                  "Lower_CI": comp_rod_packing_large_DF["Emission Rate (lower)"].sum(),
                                                                  "Upper_CI": comp_rod_packing_large_DF["Emission Rate (upper)"].sum(),
                                                                  "MTTR": comp_rod_packing_large_DF["MTTR (s)"].mean(),
                                                                  "MTBF": comp_rod_packing_large_DF["MTBF (s)"].mean()},
                         "Compressor Starter Vent Leak": {"Mean": comp_starter_vent_DF["Emission Rate (mean)"].sum(),
                                                          "Lower_CI": comp_starter_vent_DF["Emission Rate (lower)"].sum(),
                                                          "Upper_CI": comp_starter_vent_DF["Emission Rate (upper)"].sum(),
                                                          "MTTR": comp_starter_vent_DF["MTTR (s)"].mean(),
                                                          "MTBF": comp_starter_vent_DF["MTBF (s)"].mean()},
                         "Flare Component Leak": {"Mean": flare_comp_DF["Emission Rate (mean)"].sum(),
                                                  "Lower_CI": flare_comp_DF["Emission Rate (lower)"].sum(),
                                                  "Upper_CI": flare_comp_DF["Emission Rate (upper)"].sum(),
                                                  "MTTR": flare_comp_DF["MTTR (s)"].mean(),
                                                  "MTBF": flare_comp_DF["MTBF (s)"].mean()},
                         "Flared Gas Operating": {"Mean": flared_op_DF["Emission Rate (mean)"].sum(),
                                                  "Lower_CI": flared_op_DF["Emission Rate (lower)"].sum(),
                                                  "Upper_CI": flared_op_DF["Emission Rate (upper)"].sum(),
                                                  "MTTR": flared_op_DF["MTTR (s)"].mean(),
                                                  "MTBF": flared_op_DF["MTBF (s)"].mean()},
                         "Flared Gas Malfunction": {"Mean": flared_mal_DF["Emission Rate (mean)"].sum(),
                                                    "Lower_CI": flared_mal_DF["Emission Rate (lower)"].sum(),
                                                    "Upper_CI": flared_mal_DF["Emission Rate (upper)"].sum(),
                                                    "MTTR": flared_mal_DF["MTTR (s)"].mean(),
                                                    "MTBF": flared_mal_DF["MTBF (s)"].mean()},
                         "Unflared Gas from Flare": {"Mean": flared_unlit_DF["Emission Rate (mean)"].sum(),
                                                     "Lower_CI": flared_unlit_DF["Emission Rate (lower)"].sum(),
                                                     "Upper_CI": flared_unlit_DF["Emission Rate (upper)"].sum(),
                                                     "MTTR": flared_unlit_DF["MTTR (s)"].mean(),
                                                     "MTBF": flared_unlit_DF["MTBF (s)"].mean()},
                         "Leaks On Misc Equipment On Wellpad": {"Mean": misc_DF["Emission Rate (mean)"].sum(),
                                                                "Lower_CI": misc_DF["Emission Rate (lower)"].sum(),
                                                                "Upper_CI": misc_DF["Emission Rate (upper)"].sum(),
                                                                "MTTR": misc_DF["MTTR (s)"].mean(),
                                                                "MTBF": misc_DF["MTBF (s)"].mean()}}


# Loop through the facilities and reconcile emissions data with inventory:
Inventory_OGIbased = {"Mean": 0, "Lower": 0, "Upper": 0}
for ID in range(1, 101, 1):
    # Obtain Measurements for this facility
    thisFacility_aerial = Aerial_DF.loc[Aerial_DF["Facility number"] == ID]
    thisFacility_OGI = OGI_DF.loc[OGI_DF["Facility number"] == ID]
    thisFacility_OGI = thisFacility_OGI.reset_index(drop=True)
    thisFacility_Flux = Flux_DF.loc[Flux_DF["Facility number"] == ID]
    thisFacility_Flux = thisFacility_Flux.reset_index(drop=True)

    # Sort thisFacility_aerial according to "Start Time"
    thisFacility_aerial = thisFacility_aerial.sort_values(by=["Start Time"], ascending=True, inplace=False)

    # Stage 1: Re-calculate inventory for this facility based on OGI survey result during the spring. Note that this
    # OGI campaign overlaps with the first quarter aerial measurement campaign, hence, it is assumed that the aerial
    # campaign measured everything found during the survey.

    MII_dict_v1 = {}  # Initialize dictionary for calculating inventory detected during OGI survey
    MII_dict_v2 = {}  # Initialize dictionary for calculating inventory based on equipment
    MII_dict_spring = {}  # Initialize dictionary for conducting measurement informed inventory - spring
    MII_dict_summer = {}  # Initialize dictionary for conducting measurement informed inventory - summer
    MII_dict_fall = {}  # Initialize dictionary for conducting measurement informed inventory - fall
    MII_dict_winter = {}  # Initialize dictionary for conducting measurement informed inventory - winter
    MII = {}  # Initialize dictionary for storing facility-level emissions

    # Assess detection results from OGI survey
    for emitter in Map_Dict.keys():
        if thisFacility_OGI.loc[0, str(emitter)] == "Y":
            MII_dict_v1[str(emitter)] = {"Mean": inventoryByEmitterCat[Map_Dict[str(emitter)]]["Mean"],
                                         "lower": inventoryByEmitterCat[Map_Dict[str(emitter)]]["Lower_CI"],
                                         "upper": inventoryByEmitterCat[Map_Dict[str(emitter)]]["Upper_CI"]}
            # Sum inventory based on OGI survey result
            Inventory_OGIbased["Mean"] = Inventory_OGIbased["Mean"] + inventoryByEmitterCat[Map_Dict[str(emitter)]]["Mean"]
            Inventory_OGIbased["Lower"] = Inventory_OGIbased["Lower"] + inventoryByEmitterCat[Map_Dict[str(emitter)]]["Lower_CI"]
            Inventory_OGIbased["Upper"] = Inventory_OGIbased["Upper"] + inventoryByEmitterCat[Map_Dict[str(emitter)]]["Upper_CI"]
        else:
            MII_dict_v1[str(emitter)] = {"Mean": 0, "lower": 0, "upper": 0}
            # Sum inventory based on OGI survey result
            Inventory_OGIbased["Mean"] = Inventory_OGIbased["Mean"] + 0
            Inventory_OGIbased["Lower"] = Inventory_OGIbased["Lower"] + 0
            Inventory_OGIbased["Upper"] = Inventory_OGIbased["Upper"] + 0

    # Evaluate Inventory based on OGI survey results
    MII_dict_v2["Wellhead"] = {"Mean": MII_dict_v1["Wellhead Component Leak"]["Mean"],
                               "lower": MII_dict_v1["Wellhead Component Leak"]["lower"],
                               "upper": MII_dict_v1["Wellhead Component Leak"]["upper"]}
    MII_dict_v2["Separators"] = {"Mean": MII_dict_v1["Separator Component Leak"]["Mean"],
                                 "lower": MII_dict_v1["Separator Component Leak"]["lower"],
                                 "upper": MII_dict_v1["Separator Component Leak"]["upper"]}
    MII_dict_v2["TankBattery"] = {"Mean": MII_dict_v1["Tank Battery Component Leak"]["Mean"] +
                                          MII_dict_v1["Tank Vents Large Emitter"]["Mean"],
                                  "lower": MII_dict_v1["Tank Battery Component Leak"]["lower"] +
                                           MII_dict_v1["Tank Vents Large Emitter"]["lower"],
                                  "upper": MII_dict_v1["Tank Battery Component Leak"]["upper"] +
                                           MII_dict_v1["Tank Vents Large Emitter"]["upper"]}
    MII_dict_v2["Compressor"] = {"Mean": MII_dict_v1["Compressor Component Leak"]["Mean"] +
                                         MII_dict_v1["Compressor Blowdown Vent Leak"]["Mean"] +
                                         MII_dict_v1["Driver Exhaust"]["Mean"] +
                                         MII_dict_v1["Compressor Single-Unit Vent Leak"]["Mean"] +
                                         MII_dict_v1["Compressor Rod Packing Large Emitter"]["Mean"] +
                                         MII_dict_v1["Compresor Single-Unit Vent Large Emitter"]["Mean"],
                                 "lower": MII_dict_v1["Compressor Component Leak"]["lower"] +
                                          MII_dict_v1["Compressor Blowdown Vent Leak"]["lower"] +
                                          MII_dict_v1["Driver Exhaust"]["lower"] +
                                          MII_dict_v1["Compressor Single-Unit Vent Leak"]["lower"] +
                                          MII_dict_v1["Compressor Rod Packing Large Emitter"]["lower"] +
                                          MII_dict_v1["Compresor Single-Unit Vent Large Emitter"]["lower"],
                                 "upper": MII_dict_v1["Compressor Component Leak"]["upper"] +
                                          MII_dict_v1["Compressor Blowdown Vent Leak"]["upper"] +
                                          MII_dict_v1["Driver Exhaust"]["upper"] +
                                          MII_dict_v1["Compressor Single-Unit Vent Leak"]["upper"] +
                                          MII_dict_v1["Compressor Rod Packing Large Emitter"]["upper"] +
                                          MII_dict_v1["Compresor Single-Unit Vent Large Emitter"]["upper"]}
    MII_dict_v2["Flare"] = {"Mean": MII_dict_v1["Flared Gas Malfunction"]["Mean"] +
                                    MII_dict_v1["Flare Component Leak"]["Mean"] +
                                    MII_dict_v1["Flared Gas Operating"]["Mean"] +
                                    MII_dict_v1["Unflared Gas from Flare"]["Mean"],
                            "lower": MII_dict_v1["Flared Gas Malfunction"]["lower"] +
                                     MII_dict_v1["Flare Component Leak"]["lower"] +
                                     MII_dict_v1["Flared Gas Operating"]["lower"] +
                                     MII_dict_v1["Unflared Gas from Flare"]["lower"],
                            "upper": MII_dict_v1["Flared Gas Malfunction"]["upper"] +
                                     MII_dict_v1["Flare Component Leak"]["upper"] +
                                     MII_dict_v1["Flared Gas Operating"]["upper"] +
                                     MII_dict_v1["Unflared Gas from Flare"]["upper"]}
    MII_dict_v2["Misc"] = {"Mean": MII_dict_v1["Leaks On Misc Equipment On Wellpad"]["Mean"],
                           "lower": MII_dict_v1["Leaks On Misc Equipment On Wellpad"]["lower"],
                           "upper": MII_dict_v1["Leaks On Misc Equipment On Wellpad"]["upper"]}


    # Stage 2: Using the OGI-survey results, update measurement result for spring aerial campaign.
    thisFacility_aerial_spring = thisFacility_aerial.head(1)
    thisFacility_aerial_spring = thisFacility_aerial_spring.reset_index(drop=True)
    for i, equipment in enumerate(map_aerial_dict.keys()):
        measuredRate = thisFacility_aerial_spring.loc[0, str(equipment)]
        inventory = MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"]  # The mean of calculated inventory for this equipment
        if (measuredRate <= 0) and (inventory <= 1):
            MII_dict_spring[str(list(map_aerial_dict.values())[i])] = {"Mean": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"],
                                                                       "lower": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["lower"],
                                                                       "upper": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["upper"]}
        else:
            MII_dict_spring[str(list(map_aerial_dict.values())[i])] = {"Mean": measuredRate, "lower": measuredRate, "upper": measuredRate}

    MII["SPRING"] = {"Mean": MII_dict_spring["Wellhead"]["Mean"] + MII_dict_spring["Separators"]["Mean"] +
                             MII_dict_spring["TankBattery"]["Mean"] + MII_dict_spring["Compressor"]["Mean"] +
                             MII_dict_spring["Flare"]["Mean"] + MII_dict_spring["Misc"]["Mean"],
                     "Lower": MII_dict_spring["Wellhead"]["lower"] + MII_dict_spring["Separators"]["lower"] +
                              MII_dict_spring["TankBattery"]["lower"] + MII_dict_spring["Compressor"]["lower"] +
                              MII_dict_spring["Flare"]["lower"] + MII_dict_spring["Misc"]["lower"],
                     "Upper": MII_dict_spring["Wellhead"]["upper"] + MII_dict_spring["Separators"]["upper"] +
                              MII_dict_spring["TankBattery"]["upper"] + MII_dict_spring["Compressor"]["upper"] +
                              MII_dict_spring["Flare"]["upper"] + MII_dict_spring["Misc"]["upper"]}

    # Stage 3: Using the OGI-survey results, update measurement result for summer aerial campaign.
    thisFacility_aerial_summer = thisFacility_aerial.iloc[1:2]
    thisFacility_aerial_summer = thisFacility_aerial_summer.reset_index(drop=True)
    for i, equipment in enumerate(map_aerial_dict.keys()):
        measuredRate = thisFacility_aerial_summer.loc[0, str(equipment)]
        inventory = MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"] # The mean of calculated inventory for this equipment
        if (measuredRate <= 0) and (inventory <= 1):
            MII_dict_summer[str(list(map_aerial_dict.values())[i])] = {"Mean": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"],
                                                                       "lower": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["lower"],
                                                                       "upper": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["upper"]}
        else:
            MII_dict_summer[str(list(map_aerial_dict.values())[i])] = {"Mean": measuredRate, "lower": measuredRate, "upper": measuredRate}

    MII["SUMMER"] = {"Mean": MII_dict_summer["Wellhead"]["Mean"] + MII_dict_summer["Separators"]["Mean"] +
                             MII_dict_summer["TankBattery"]["Mean"] + MII_dict_summer["Compressor"]["Mean"] +
                             MII_dict_summer["Flare"]["Mean"] + MII_dict_summer["Misc"]["Mean"],
                     "Lower": MII_dict_summer["Wellhead"]["lower"] + MII_dict_summer["Separators"]["lower"] +
                              MII_dict_summer["TankBattery"]["lower"] + MII_dict_summer["Compressor"]["lower"] +
                              MII_dict_summer["Flare"]["lower"] + MII_dict_summer["Misc"]["lower"],
                     "Upper": MII_dict_summer["Wellhead"]["upper"] + MII_dict_summer["Separators"]["upper"] +
                              MII_dict_summer["TankBattery"]["upper"] + MII_dict_summer["Compressor"]["upper"] +
                              MII_dict_summer["Flare"]["upper"] + MII_dict_summer["Misc"]["upper"]}


    # Stage 4: Using the OGI-survey results, update measurement result for fall aerial campaign.
    thisFacility_aerial_fall = thisFacility_aerial.iloc[2:3]
    thisFacility_aerial_fall = thisFacility_aerial_fall.reset_index(drop=True)
    for i, equipment in enumerate(map_aerial_dict.keys()):
        measuredRate = thisFacility_aerial_fall.loc[0, str(equipment)]
        inventory = MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"]  # The mean of calculated inventory for this equipment
        if (measuredRate <= 0) and (inventory <= 1):
            MII_dict_fall[str(list(map_aerial_dict.values())[i])] = {
                "Mean": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"],
                "lower": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["lower"],
                "upper": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["upper"]}
        else:
            MII_dict_fall[str(list(map_aerial_dict.values())[i])] = {"Mean": measuredRate,
                                                                     "lower": measuredRate,
                                                                     "upper": measuredRate}

    fall = {"Mean": MII_dict_fall["Wellhead"]["Mean"] + MII_dict_fall["Separators"]["Mean"] +
                    MII_dict_fall["TankBattery"]["Mean"] + MII_dict_fall["Compressor"]["Mean"] +
                    MII_dict_fall["Flare"]["Mean"] + MII_dict_fall["Misc"]["Mean"],
            "Lower": MII_dict_fall["Wellhead"]["lower"] + MII_dict_fall["Separators"]["lower"] +
                     MII_dict_fall["TankBattery"]["lower"] + MII_dict_fall["Compressor"]["lower"] +
                     MII_dict_fall["Flare"]["lower"] + MII_dict_fall["Misc"]["lower"],
            "Upper": MII_dict_fall["Wellhead"]["upper"] + MII_dict_fall["Separators"]["upper"] +
                     MII_dict_fall["TankBattery"]["upper"] + MII_dict_fall["Compressor"]["upper"] +
                     MII_dict_fall["Flare"]["upper"] + MII_dict_fall["Misc"]["upper"]}

    # Stage 5: Compare flux measurements with scaled aerial MII data for this campaign (LDL of flux method = 2 kg)
    if fall["Mean"] < 2: # This implies that the mean facility measurement gotten by adding equipment sources could not be detected by the flux method
        MII["FALL"] = fall
    else:
        MII["FALL"] = {"Mean": thisFacility_Flux.loc[0, "Flux (kg/hr)"],
                       "Lower": thisFacility_Flux.loc[0, "Flux (kg/hr)"],
                       "Upper": thisFacility_Flux.loc[0, "Flux (kg/hr)"]}

    # Stage 6: Using the OGI-survey results, update measurement result for winter aerial campaign.
    thisFacility_aerial_winter = thisFacility_aerial.iloc[3:4]
    thisFacility_aerial_winter = thisFacility_aerial_winter.reset_index(drop=True)
    for i, equipment in enumerate(map_aerial_dict.keys()):
        measuredRate = thisFacility_aerial_winter.loc[0, str(equipment)]
        inventory = MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"]  # The mean of calculated inventory for this equipment
        if (measuredRate <= 0) and (inventory <= 1):
            MII_dict_winter[str(list(map_aerial_dict.values())[i])] = {
                "Mean": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["Mean"],
                "lower": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["lower"],
                "upper": MII_dict_v2[str(list(map_aerial_dict.values())[i])]["upper"]}
        else:
            MII_dict_winter[str(list(map_aerial_dict.values())[i])] = {"Mean": measuredRate,
                                                                       "lower": measuredRate,
                                                                       "upper": measuredRate}

    MII["WINTER"] = {"Mean": MII_dict_winter["Wellhead"]["Mean"] + MII_dict_winter["Separators"]["Mean"] +
                             MII_dict_winter["TankBattery"]["Mean"] + MII_dict_winter["Compressor"]["Mean"] +
                             MII_dict_winter["Flare"]["Mean"] + MII_dict_winter["Misc"]["Mean"],
                     "Lower": MII_dict_winter["Wellhead"]["lower"] + MII_dict_winter["Separators"]["lower"] +
                              MII_dict_winter["TankBattery"]["lower"] + MII_dict_winter["Compressor"]["lower"] +
                              MII_dict_winter["Flare"]["lower"] + MII_dict_winter["Misc"]["lower"],
                     "Upper": MII_dict_winter["Wellhead"]["upper"] + MII_dict_winter["Separators"]["upper"] +
                              MII_dict_winter["TankBattery"]["upper"] + MII_dict_winter["Compressor"]["upper"] +
                              MII_dict_winter["Flare"]["upper"] + MII_dict_winter["Misc"]["upper"]}

    # Stage 7: Determine the type of distribution formed by the MII aerial measurement data, then use MC to scale these
    # measurements to annual averages.

    MII_facility_dist = []
    distribution4MC = ""
    # Draw 1000 samples from the lower and upper data for the total of each seasonal campaign while assuming a uniform distribution
    for season in MII.keys():
        # Assume uniform distribution within the CI range for simplicity
        samples = np.random.uniform(low=MII[str(season)]["Lower"], high=MII[str(season)]["Upper"], size=mc)
        MII_facility_dist.extend(samples)

    # # We check for normality of the distribution, so to determine if to use normal or log normal distribution when scaling these aerial MII data
    # # Using Shapiro Test
    # shapiro_stat, shapiro_p = stats.shapiro(x=np.array(MII_facility_dist))
    # # Using Kolmogorov-Smirnov test
    # ks_stat, ks_p = stats.kstest(rvs=np.array(MII_facility_dist), cdf='norm')
    #
    # # Check for test results assuming an alpha value of 5% (0.05)
    # if (shapiro_p > 0.05) and (ks_p > 0.05):
    #     print("Both tests suggest that the aerial MII data are likely normally distributed")
    #     distribution4MC = "norm"
    # else:
    #     print("Both tests or one of the test suggest that the aerial MII data is not normally distributed")
    #     distribution4MC = "lognorm"
    #
    # # Conduct Monte Carlo Simualation to Scale these aerial MII over the year
    # mean = np.mean(MII_facility_dist)
    # std_dev = np.std(MII_facility_dist)
    #
    # if distribution4MC == "norm":
    #     # Simulate annualized emissions using random normal distribution
    #     simulated_emissions = np.random.normal(loc=mean, scale=std_dev, size=mc)
    # else:
    #     # Simulate annualized emissions using lognormal distribution (skewed)
    #     simulated_emissions = np.random.lognormal(mean=mean, sigma=std_dev, size=mc)

    # Using MC simulation, if we conducted facility measurements every day of the 365 days over mc times, we will have
    MC_sim = np.random.choice(a=MII_facility_dist, size=mc)

    # Evaluate the mean and the 2.5 and 97.5 percentiles of the above distribution
    stats = evaluate_ci(data=MC_sim, confidence=0.95) # mean = stats[0], lower = stats[1], upper = stats[2]

    # Append facility ID to MII dictionary
    MII["Facility ID"] = ID

    # Append to final dataframe
    ReconciledDF = pd.concat([ReconciledDF, pd.DataFrame({"Facility ID": [ID], "Mean": [stats[0]], "Lower": [stats[1]],
                                                          "Upper": stats[2]})])
    ReconciledDF = ReconciledDF.reset_index(drop=True)

# Summary of Analysis
print(f"Summary of annual inventory for all 100 facilities in kg CH4/h: {r_mean_total*100} ({r_lower_total*100}, {r_upper_total*100}) kg CH4/h")
print(f"Summary of annual inventory for all 100 facilities in Gg CH4: {mean_total * 100 * 0.000001} ({lower_total * 100 * 0.000001}, {upper_total * 100 * 0.000001}) Gg CH4/year")
MII_100_mean = ReconciledDF["Mean"].sum()
MII_100_lower = ReconciledDF["Lower"].sum()
MII_100_upper = ReconciledDF["Upper"].sum()
OGI_100_mean = Inventory_OGIbased["Mean"]
OGI_100_lower = Inventory_OGIbased["Lower"]
OGI_100_upper = Inventory_OGIbased["Upper"]
print(f"Summary of OGI-informed inventory calculation for all 100 facilities: {OGI_100_mean} ({OGI_100_lower}, {OGI_100_upper}) kg CH4/h")
print(f"Summary of Measuremnt Informed Inventory (MII) for all 100 facilities: {MII_100_mean} ({MII_100_lower}, {MII_100_upper}) kg CH4/h")
print(f"Summary of Measuremnt Informed Inventory (MII) for all 100 facilities: {MII_100_mean * 8760 * 0.000001} ({MII_100_lower * 8760 * 0.000001}, {MII_100_upper * 8760 * 0.000001}) Gg CH4/year")



