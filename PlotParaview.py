import os
import sys
import json
import numpy as np
import re
import matplotlib.pyplot as plt

from paraview.simple import *

class PlotParaview:

  def __init__(self, dataDirectory, animateFracture=False):
    
    # Set global settings
    paraview.simple._DisableFirstRenderCameraReset() # disable automatic camera reset on 'Show'

    # TODO: Load from json
    plotSettings = {
        'cameraX': 0.5,
        'cameraY': 0.5,
        'cameraXZoomOffset': -0.15,
        'cameraYZoomOffset': -0.25,
        'cameraScale': 25.0,
        'cameraScaleZoom': 0.15,
        'resolutionX': 1600,
        'resolutionY': 1600,
        'aCrack': 0.35,
        'Lx': 300.0,
        'Ly': 300.0,
        'thk': 2.0,
        'showScalarBar': False,
        'scalarBarRangeLow': 0.0,
        'scalarBarRangeHigh': 0.3,
        'limitScalarBar': True,
        'scalarBarLength': 0.6,
        'scalarBarThickness': 30,
        'scalarBarTitleFontSize': 30,
        'scalarBarLabelFontSize': 30,
        'scalarBarTitle': 'Element Damage',
        'scalarBarHorizontalTitle': False,
        'scalarBarOrientation': 'Vertical',
        'scalarBarLabelFormat': "%-#1.1f",
        'scalarBarColorMap': 'Oranges'
    }

    self.animateFracture = animateFracture
    self.dataDirectory = dataDirectory
    self.darkMode = False
    self.useRenderingLight = True
    self.viewDeformed = False
    self.removeBrokenElements = True
    self.thk = plotSettings['thk']
    self.scalar = 'PEEQ_IntegrationPointsBottom, (fraction = -1.0)' #'Element Damage'
      # Camera 
    self.zoomPlot = False
    if not self.zoomPlot:
      self.cameraX = plotSettings['cameraX']*plotSettings['Lx']
      self.cameraY = plotSettings['cameraY']*plotSettings['Ly']
      self.cameraScale = 1.2*np.max([plotSettings['Lx'],plotSettings['Ly']])/2 # 1.0
    else:
      self.cameraX = plotSettings['aCrack'] + \
                      plotSettings['cameraXZoomOffset']*plotSettings['Lx']
      self.cameraY = (0.5 + plotSettings['cameraYZoomOffset'])*plotSettings['Ly']
      self.cameraScale = plotSettings['cameraScaleZoom'] #0.15
    self.resolutionX = plotSettings['resolutionX']
    self.resolutionY = plotSettings['resolutionY']
    # Color bar
    self.scalarBarNumberOfTableValues = 255
    # self.scalarBarOrientation = 'Horizontal'
    # self.scalarBarPosition = [0.25, 0.025]
    # self.scalarBarLength = 0.5
    # self.scalarBarThickness = 30
    # self.scalarBarTitleFontSize = 35
    # self.scalarBarLabelFontSize = 20
    self.scalarBarTitle = plotSettings['scalarBarTitle'] #'Element Damage'
    self.scalarBarHorizontalTitle = plotSettings['scalarBarHorizontalTitle']
    self.scalarBarOrientation = plotSettings['scalarBarOrientation']
    self.scalarBarLength = plotSettings['scalarBarLength'] # 0.6
    self.scalarBarPosition = [0.89, (1-self.scalarBarLength)/2] # [0.85, (1-self.scalarBarLength)/2]
    self.scalarBarThickness = plotSettings['scalarBarThickness'] # 60
    self.scalarBarTitleFontSize = plotSettings['scalarBarTitleFontSize'] # 110
    self.scalarBarLabelFontSize = plotSettings['scalarBarLabelFontSize'] # 75
    self.scalarBarTitleFontFamily='Times'
    self.scalarBarLabelFontFamily='Times'
    self.showScalarBar = plotSettings['showScalarBar']
    self.scalarBarRangeLow = plotSettings['scalarBarRangeLow']
    self.scalarBarRangeHigh = plotSettings['scalarBarRangeHigh']
    self.limitScalarBar = plotSettings['limitScalarBar']
    self.scalarBarLabelFormat = plotSettings['scalarBarLabelFormat']
    self.scalarBarColorMap = plotSettings['scalarBarColorMap']

    # Load broken elements
    try:
      self.brokenElements = np.loadtxt(self.dataDirectory + "../broken-edges.csv", delimiter=',')
    except:
      print("No broken elements file found!")
      self.brokenElements = np.empty((0,6))
    
    
  def plotAndAnimate(self):
    """ Plot and animate the solution """

    grid, renderView, nSteps = self.loadFiles()
    
    print(f"Finished loading {nSteps} .vtu files from: {self.dataDirectory.split('/')[-1]}")

    tube, extract_active = self.extractAndCreateTubes(grid, renderView)

    layout = self.setScalarBarSettings(renderView, tube)

    print(self.dataDirectory+"/screenshot.png")

    layout = self.setCameraSettings(renderView, tube)

    if not self.animateFracture:
      self.saveFailurePath(renderView, tube)
    else:
      self.saveAnimation(renderView, tube)

  def loadFiles(self):

    excludeFiles = ["undeformed-mesh.vtu", "undeformed-mesh-unrefined.vtu"]
    dataPaths = [os.path.join(self.dataDirectory, file)
                 for file in sorted(os.listdir(self.dataDirectory))
                 if file.endswith(".vtu") and file not in excludeFiles]
    dataPaths = self.natural_sort(dataPaths)[1:]  # Sort and exclude first file (undeformed)
    self.nFrames = len(dataPaths)

    # create a new 'XML Unstructured Grid Reader'
    grid = XMLUnstructuredGridReader(registrationName='unitCell-step-0.vtu*',  # Updated: Use wildcard for component access
                                     FileName=dataPaths)

    # get animation scene
    animationScene1 = GetAnimationScene()

    # get the time-keeper
    timeKeeper1 = GetTimeKeeper()

    # update animation scene based on data timesteps
    animationScene1.UpdateAnimationUsingDataTimeSteps()

    # Properties modified on grid
    grid.TimeArray = 'None'

    # get active view
    renderView1 = GetActiveViewOrCreate('RenderView')

    # show data in view
    gridDisplay = Show(grid, renderView1, 'UnstructuredGridRepresentation')

    # get the material library
    materialLibrary1 = GetMaterialLibrary()

    # update the view to ensure updated data information
    renderView1.Update()

    # create a new 'Calculator'
    calculator1 = Calculator(registrationName='Calculator1', Input=grid)
    calculator1.Function = 'U_U1*iHat+U_U2*jHat'

    # hide data in view
    Hide(grid, renderView1)

    # update the view to ensure updated data information
    renderView1.Update()

    # hide data in view
    Hide(calculator1, renderView1)

    # update the view to ensure updated data information
    renderView1.Update()

    renderView = renderView1

    # Make background white
    if not self.darkMode:
      renderView.UseColorPaletteForBackground = 0
      renderView.Background = [1, 1, 1] #[0.98, 0.98, 0.98]
      renderView.UseLight = 0

      # find settings proxy
      colorPalette = GetSettingsProxy('ColorPalette')

      # Properties modified on colorPalette
      colorPalette.Text = [0.0, 0.0, 0.0]
    elif self.darkMode:
      renderView.UseColorPaletteForBackground = 0
      renderView.Background = [0/255, 10/255, 10/255]
      renderView.UseLight = 0

      # find settings proxy
      colorPalette = GetSettingsProxy('ColorPalette')

      # Properties modified on colorPalette
      colorPalette.Text = [1.0, 1.0, 1.0]

    nSteps = 1 #len(dataPaths)

    if self.removeBrokenElements:
      if not self.animateFracture:
        select = f'(in1d(id,[{np.array2string(self.brokenElements[:,5].astype("int"),separator=",")}]))'
        QuerySelect(QueryString=select, 
                    FieldType='CELL', InsideOut=1)
        extractSelection = ExtractSelection(registrationName='ExtractSelection', Input=calculator1)
        Hide(calculator1, renderView)
      else:
        QuerySelect(QueryString='(mag(S_CentroidBottomfraction10) >= 1e-9)', FieldType='CELL', InsideOut=0)
        extractSelection = ExtractSelection(registrationName='ExtractSelection', Input=calculator1)
        Hide(calculator1, renderView)

    grid = ExtractSurface(registrationName='ExtractSurface', Input=extractSelection if self.removeBrokenElements else calculator1)

    return grid, renderView, nSteps

  def extractAndCreateTubes(self, grid, renderView):

    # Create a new 'Tube'
    tube = Tube(registrationName='Tube', Input=grid if self.removeBrokenElements else grid)
    tube.Scalars = ['POINTS', 'Fr']
    tube.Vectors = ['POINTS', 'Displacements']
    tube.Radius = self.thk/2
    tube.NumberofSides = 16

    # show data in view
    extract_active = Show(tube, renderView, 'GeometryRepresentation')
    tube = GetActiveSource()

    return tube, extract_active

  def setScalarBarSettings(self, renderView, tube):

    # get display properties
    tubeDisplay = GetDisplayProperties(tube, view=renderView)

    # set scalar coloring
    ColorBy(tubeDisplay, ('CELLS', self.scalar))

    # rescale color and/or opacity maps used to include current data range
    tubeDisplay.RescaleTransferFunctionToDataRange(True, False)

    # show color bar/color legend
    tubeDisplay.SetScalarBarVisibility(renderView, True)

    # # get color transfer function/color map for 'ElementDamage'
    # elementDamageLUT = GetColorTransferFunction(self.scalar)

    # # get opacity transfer function/opacity map for 'ElementDamage'
    # elementDamagePWF = GetOpacityTransferFunction(self.scalar)

    # # get 2D transfer function for 'ElementDamage'
    # elementDamageTF2D = GetTransferFunction2D(self.scalar)

    # get layout
    layout = GetLayout()

    scalarBar_LUT = GetColorTransferFunction(self.scalar)

    # Rescale transfer function
    if self.limitScalarBar:
        scalarBar_LUT.AutomaticRescaleRangeMode = 'Never'
        scalarBar_LUT.RescaleTransferFunction(self.scalarBarRangeLow, 
                                              self.scalarBarRangeHigh)

    scalarBar = GetScalarBar(scalarBar_LUT, renderView)
    scalarBar.Title= self.scalarBarTitle
    scalarBar.ComponentTitle = ''
    scalarBar.AutomaticLabelFormat = 0
    scalarBar.LabelFormat = self.scalarBarLabelFormat
    scalarBar.RangeLabelFormat = self.scalarBarLabelFormat
    scalarBar.Orientation = self.scalarBarOrientation
    scalarBar.Position = self.scalarBarPosition
    scalarBar.ScalarBarLength = self.scalarBarLength
    scalarBar.ScalarBarThickness = self.scalarBarThickness
    scalarBar.TitleFontSize = self.scalarBarTitleFontSize
    scalarBar.LabelFontSize = self.scalarBarLabelFontSize
    scalarBar.TitleFontFamily= self.scalarBarTitleFontFamily
    scalarBar.LabelFontFamily= self.scalarBarLabelFontFamily
    scalarBar.HorizontalTitle = self.scalarBarHorizontalTitle
    scalarBar_LUT.ApplyPreset(self.scalarBarColorMap, True)
    if self.scalarBarColorMap == "Oranges":
        scalarBar_LUT.InvertTransferFunction()
    scalarBar_LUT.NumberOfTableValues = self.scalarBarNumberOfTableValues
    scalarBar.WindowLocation = 'Any Location'

    return layout

  def setCameraSettings(self, renderView, tube):

    # get layout
    layout = GetLayout()

    # layout/tab size in pixels
    layout.SetSize(self.resolutionX, self.resolutionY)  #TODO: Uncomment this for screenshots

    # current camera placement for renderView1
    renderView.InteractionMode = '2D'
    renderView.CameraPosition = [self.cameraX, self.cameraY, 1]
    renderView.CameraFocalPoint = [self.cameraX, self.cameraY, 0]
    renderView.CameraParallelScale = self.cameraScale
    renderView.CameraParallelProjection = 1
    renderView.OrientationAxesVisibility = 0

    if self.useRenderingLight:
      renderView.UseLight = 1
    else:
      renderView.UseLight = 0

    return layout
    
  def saveAnimation(self, renderView, tube):

    Hide(tube, renderView)
    tube = WarpByVector(registrationName='WarpByVector', Input=tube)
    tube.Vectors = ['POINTS', 'Result']

    # Show / hide scalar bar
    displayProperties = GetDisplayProperties(tube, view=renderView)
    displayProperties.SetScalarBarVisibility(renderView, self.showScalarBar)

    RenderAllViews()
    
    # Save animation
    out_path = f"{self.dataDirectory}/crack-path-animation"
    SaveAnimation(out_path+'.png', renderView,  
                  ImageResolution=[self.resolutionX, self.resolutionY])
    
  def save_one_frame(self, layout, extract_active):

    # Go to last animation scene
    animationScene = GetAnimationScene()

    if self.benchmark_analysis:
      animationScene.GoToFirst()
    else:
      animationScene.GoToLast()

    # Rescale colorbar to final iteration
    extract_active.RescaleTransferFunctionToDataRange(False, True)
    scalarBar_LUT = GetColorTransferFunction(self.scalar)
    
    # Rescale transfer function
    if self.limitScalarBar and self.scalar == 'xVec':
      scalarBar_LUT.AutomaticRescaleRangeMode = 'Never'
      scalarBar_LUT.RescaleTransferFunction(0, 1)
    elif self.limitScalarBar and self.scalar == 'sigma_x_relaxed':
      scalarBar_LUT.AutomaticRescaleRangeMode = 'Never'
      scalarBar_LUT.RescaleTransferFunction(self.scalarBarRange_low, 
                                            self.scalarBarRange_high)

    RenderAllViews()

    # Show / hide scalar bar
    activeSource = GetActiveSource()
    renderView1 = GetActiveViewOrCreate('RenderView')
    displayProperties = GetDisplayProperties(activeSource, view=renderView1)
    displayProperties.SetScalarBarVisibility(renderView1, self.showScalarBar)

    SaveScreenshot(self.out_path+'.png',layout, 
                   ImageResolution=[self.resolution_x, self.resolution_y])

  def saveFailurePath(self, renderView, tube):

    if self.viewDeformed:
      Hide(tube, renderView)
      tube = WarpByVector(registrationName='WarpByVector', Input=tube)
      tube.Vectors = ['POINTS', 'Result']
      
    # Go to last animation scene
    animationScene1 = GetAnimationScene()
    animationScene1.GoToLast()

    displayProperties = GetDisplayProperties(tube, view=renderView)
    displayProperties.SetScalarBarVisibility(renderView, self.showScalarBar)

    N = np.shape(self.brokenElements)[0]
    cmap = plt.get_cmap('viridis')
    # cmap.N = N
    cmapList = np.array([cmap(i) for i in range(cmap.N)])
    # cmap = cmap.from_list("Custom cmap", cmapList[0:], cmap.N)

    if 0:    # Show lines between broken elements
      for e, element in enumerate(self.brokenElements):
        xPos = element[2]
        yPos = element[3]
        xPosNext = self.brokenElements[e+1][2] if e < len(self.brokenElements)-1 else xPos
        yPosNext = self.brokenElements[e+1][3] if e < len(self.brokenElements)-1 else yPos
        line = Line(registrationName='Line')
        line.Point1 = [xPos, yPos, self.thk]
        line.Point2 = [xPosNext, yPosNext, self.thk]
        lineDisplay = GetDisplayProperties(line, view=renderView)
        lineDisplay.DiffuseColor = cmapList[int(255*((e+1)/N)),0:3]
        lineDisplay.LineWidth = 10
        Show(line, renderView, 'GeometryRepresentation')
    else:   # Show circles at broken element positions
      for e, element in enumerate(self.brokenElements):
        xPos = element[2]
        yPos = element[3]
        disk = Disk(registrationName='Disk')
        disk.InnerRadius = 0 #self.thk*5
        disk.OuterRadius = self.thk*3
        disk.CircumferentialResolution = 20
        diskDisplay = GetDisplayProperties(disk, view=renderView)
        # diskDisplay.AmbientColor = cmapList[e,0:3]
        diskDisplay.DiffuseColor = cmapList[int(255*((e+1)/N)),0:3]
        # diskDisplay.SpecularColor = cmapList[e,0:3]
        diskDisplay.Position = [xPos, yPos, 0]
        Show(disk, renderView, 'GeometryRepresentation')

    RenderAllViews()

    out_path = f"{self.dataDirectory}/../crack-path.png"
    SaveScreenshot(out_path,renderView, 
                   ImageResolution=[self.resolutionX, self.resolutionY])

  def export_colormap(self, RGBPoints):
    colormap = []
    for i in range(0, len(RGBPoints), 4):
      colormap.append((RGBPoints[i+1], RGBPoints[i+2], RGBPoints[i+3]))
    return colormap
  
  @staticmethod
  def natural_sort(l): 
      convert = lambda text: int(text) if text.isdigit() else text.lower()
      alphanum_key = lambda key: [convert(c) for c in re.split('([0-9]+)', key)]
      return sorted(l, key=alphanum_key)

# if __name__ == '__main__':
if len(sys.argv) < 2:
    dataDirectory = "/work3/mtaho/PhD/Abaqus/BeamFailure/unitCell/res/explicit-N-0.10-tMax-100000/BeamJob/"
    animateFracture = True
    print("Manual data directory used: ",dataDirectory)
else:
    dataDirectory = sys.argv[1]
    animateFracture = sys.argv[2]
    print("Data directory used: ",dataDirectory)

pvplotter = PlotParaview(dataDirectory,animateFracture)
pvplotter.plotAndAnimate()