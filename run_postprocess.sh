# Plot results
deactivate
module purge
module load latex/TexLive24         
module load paraviewbatch/5.12.0-mesa-24.2.2-python-3.12.4-test1
module load ffmpeg

python /work3/mtaho/PhD/Abaqus/BeamFailure/PlotStructures.py