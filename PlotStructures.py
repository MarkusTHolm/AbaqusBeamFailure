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

    def plotStructures(self, resultDirectory, animateFracture):
        subprocess.call(["pvbatch", f"{projectDirectory}/PlotParaview.py",
                         resultDirectory, str(animateFracture)])
    
    def animateStructures(self, resultDirectory, fps):
        subprocess.run(["ffmpeg", "-y", "-framerate", f"{fps}",
                         "-pattern_type", "glob", "-i",
                         f"{resultDirectory}/*.png", "-c:v", "libx264", 
                        '-crf', "22", "-pix_fmt", "yuv420p", 
                         f"{resultDirectory}/../animation.mp4"])

if __name__ == "__main__":
    
    # Parameter ranges
    valRange1 = ['']
    valRange2 = ['']

    animateFracture = True
    solutionMethod = 'explicit'
    Ns = [0.10, 0.20, 0.33]
    tMaxs = [1e5, 1e6]

    #dataDirectory = "res/from-cluster/lattice-damage-benchmark-4/"
    plotter = PlotStructures()
    for tMax in tMaxs:
        for i, N in enumerate(Ns):
            resultName = f'res/{solutionMethod}-N-{N:1.2f}-tMax-{int(tMax)}/BeamJob'
            resultDirectory = f"{dataDirectory}/{resultName}/"
            print(f"Processing {resultName}")
            plotter.plotStructures(resultDirectory, animateFracture)

            if animateFracture:
                plotter.animateStructures(resultDirectory, fps=10)
            
            
