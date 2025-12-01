import os
import subprocess
import numpy as np
import matplotlib.pyplot as plt
import json

match os.path.abspath(".").split("/")[1]:
    case "home":
        projectDirectory = "/work3/mtaho/PhD/Abaqus/BeamFailure/"
        dataDirectory = projectDirectory+"unitCell/"
    case "work3":
        projectDirectory = "/work3/mtaho/PhD/Abaqus/BeamFailure/"
        dataDirectory = projectDirectory+"unitCell/"

class PlotStructures:

    def __init__(self):
        pass

    def plotStructures(self, resultDirectory):
        subprocess.call(["pvbatch", f"{projectDirectory}/PlotParaview.py",
                         resultDirectory])

if __name__ == "__main__":
    
    # Parameter ranges
    valRange1 = ['']
    valRange2 = ['']

    #dataDirectory = "res/from-cluster/lattice-damage-benchmark-4/"
    plotter = PlotStructures()
    for i, val1 in enumerate(valRange1):
        for j, val2 in enumerate(valRange2):
            noLoadSteps = val1
            unitCellType = val2
            resultName = f"BeamJob"
            resultDirectory = f"{dataDirectory}/{resultName}/"
            print(f"Processing {resultName}")
            plotter.plotStructures(resultDirectory)
