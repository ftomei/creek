import glob
import Criteria_Rainbo_model as rainbo

basin = rainbo.BEVANO

if basin == rainbo.BEVANO:
    # km2 34.46
    inputPath = "./INPUT/BEVANO/"
    outputPath = "./OUTPUT/BEVANO/"
    criteriaOutputFileName = inputPath + "CriteriaOutput/Bevano.csv"
    all_files = glob.glob(inputPath + "Bevano_*.csv")
    precName = 'P30'
    alarmLevels = [1.5, 2.2, 3.2]
    shift_hours = 0.0

if basin == rainbo.RAVONE:
    # km2 6.17
    inputPath = "./INPUT/RAVONE/"
    outputPath = "./OUTPUT/RAVONE/"
    criteriaOutputFileName = inputPath + "CriteriaOutput/Ravone.csv"
    all_files = glob.glob(inputPath + "Test_*.csv")
    precName = 'P15'
    alarmLevels = [0.4, 1.4, 2.0]
    shift_hours = 0.25


if basin == rainbo.QUADERNA:
    # km2 23
    inputPath = "./INPUT/QUADERNA/"
    outputPath = "./OUTPUT/QUADERNA/"
    criteriaOutputFileName = inputPath + "CriteriaOutput/Quaderna.csv"
    all_files = glob.glob(inputPath + "Quaderna_*.csv")
    precName = 'P30'
    alarmLevels = [0.9, 1.3, 1.7]
    shift_hours = 1.0


if basin == rainbo.ZENA:
    # km2 77.8 (a Farneto)
    inputPath = "./INPUT/ZENA/"
    outputPath = "./OUTPUT/ZENA/"
    criteriaOutputFileName = inputPath + "CriteriaOutput/Zena.csv"
    all_files = glob.glob(inputPath + "Test_*.csv")
    precName = 'P30'
    alarmLevels = [0.7, 1.3, 2.2]
    shift_hours = 1.0
