import os
import sys
import numpy as np
import shutil

from abaqus import *
from abaqusConstants import *
from abaqus import mdb, session
import regionToolset
import mesh
import visualization
import step

def get_beam_length(meshType, size):
    match meshType:
        case "triangle":
            beam_length = size
    return beam_length

def get_beam_thickness(meshType, beam_length, relative_density):
    match meshType:
        case "triangle":
            A = 2*np.sqrt(3)
    beam_thickness = beam_length*relative_density/A
    return beam_thickness

def create_beam_model(beam_length, beam_thickness, E_s, nu_s, eps_0s, 
                      sigma_0s, eps_f, N, tMax, gamma_bar, nSteps, U, divisions,
                      meshType, meshName, solutionMethod, resultDir):

    # Make result directory
    os.makedirs(resultDir, exist_ok=True)        

    model = mdb.Model(name='BeamModel')

    # --- Geometry ---
    sketch = model.ConstrainedSketch(name='BeamSketch', sheetSize=200.0)
    sketch.Line(point1=(0.0, 0.0), point2=(beam_length, 0.0))
    part = model.Part(name='BeamWire', dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)

    nodes = np.load(f"{meshDir}/xMat-{meshName}")[:,1:3]
    nodes = np.hstack((nodes, np.zeros((nodes.shape[0], 1))))
    connectivity = np.load(f"{meshDir}/ixMat-{meshName}")[:,1:3]

    wires = []
    for i, j in connectivity:
        wires.append((nodes[i], nodes[j]))

    part.WirePolyLine(points=wires, mergeType=IMPRINT)

    # Extract min and max coordinates
    x_min = np.min(nodes[:,0])
    x_max = np.max(nodes[:,0])
    y_min = np.min(nodes[:,1])
    y_max = np.max(nodes[:,1])

    # --- Sets (on the part) ---
    tol = 1e-6
    v_bot = part.vertices.getByBoundingBox(
        xMin=0.0, xMax=x_max,
        yMin=-tol, yMax=tol,
        zMin=-tol, zMax=tol
    )
    v_top = part.vertices.getByBoundingBox(
        xMin=0.0, xMax=x_max,
        yMin=-tol+y_max, yMax=tol+y_max,
        zMin=-tol, zMax=tol
    )
    e_all = part.edges[:]

    part.Set(name='BotVertices', vertices=v_bot)
    part.Set(name='TopVertices',   vertices=v_top)
    part.Set(name='AllBeamEdges',    edges=e_all)

    # --- Material & Section ---
    strains = np.linspace(0.0, eps_f, 1000)
    stresses = sigma_0s*( 1 + (strains/eps_0s)**N ) # Power law hardening
    powerLawTable = tuple(zip(stresses, strains))

    gamma_0 = (sigma_0s**2*beam_length)/E_s*gamma_bar
    material = model.Material(name='Steel')
    material.Elastic(table=((E_s, nu_s), ))
    material.Density(table=((E_s/100, ), ))
    material.Plastic(table=powerLawTable,
                    hardening=ISOTROPIC)
    material.DuctileDamageInitiation(table=((eps_f, 0.0, 0.0), ))
    material.ductileDamageInitiation.DamageEvolution(type=ENERGY, 
                                                    table=((gamma_0, ), ))

    profile = model.RectangularProfile(name='Profile-1', a=beam_thickness, b=beam_thickness)
    section = model.BeamSection(name='Section-1',
                                material='Steel',
                                profile='Profile-1',
                                integration=DURING_ANALYSIS,
                                poissonRatio=nu_s)
    part.SectionAssignment(region=part.sets['AllBeamEdges'], sectionName='Section-1')

    # Beam local axis orientation; n1 must not be parallel to the beam tangent
    part.assignBeamSectionOrientation(method=N1_COSINES, n1=(0.0, 0.0, -1.0),
                                      region=part.sets['AllBeamEdges'])

    # --- Assembly ---
    assembly = model.rootAssembly
    assembly.DatumCsysByDefault(CARTESIAN)
    instance = assembly.Instance(name='BeamWire-1', part=part, dependent=ON)

    # Instance-level sets (propagated from part sets)
    assembly.Set(name='BotEnd',   vertices=instance.sets['BotVertices'].vertices)
    assembly.Set(name='TopEnd',  vertices=instance.sets['TopVertices'].vertices)
    assembly.Set(name='BeamEdge', edges=instance.sets['AllBeamEdges'].edges)

    # --- Step ---
    match solutionMethod:
        case "implicit":
            # model.StaticRiksStep(name='Step-1', previous='Initial', nlgeom=ON,
            #                      maxNumInc=100000)
            model.StaticStep(name='Step-1', previous='Initial', nlgeom=ON,
                             initialInc=1e-6, minInc=1e-09, maxInc=1/nSteps, maxNumInc=100000)
        case "explicit":
            model.ExplicitDynamicsStep(name='Step-1', previous='Initial', nlgeom=ON,
                                       timePeriod=tMax)

    # Output requests
    # model.fieldOutputRequests['F-Output-1'].setValues(variables=('S','SF','U','UR','LE','PE','RF','STATUS'))
    model.fieldOutputRequests['F-Output-1'].setValues(variables=('S','SF','U','UR','LE','PE','RF','STATUS'),
                                                      numIntervals=nSteps)
    model.HistoryOutputRequest(name='H-ReactFix', createStepName='Step-1',
                                variables=('U1', 'U2', 'UR3', 'RF1','RF2','RM3'),
                                region=assembly.sets['BotEnd'])
    model.HistoryOutputRequest(name='H-DispTip', createStepName='Step-1',
                                variables=('U1', 'U2', 'UR3', 'RF1','RF2','RM3'),
                                region=assembly.sets['TopEnd'])

    # # --- Mesh ---
    # # Seed and assign element type explicitly (2D beam)
    part.seedPart(size=beam_length/divisions, deviationFactor=0.1, minSizeFactor=0.1)

    # elemTypeB22 = mesh.ElemType(elemCode=B22)  # Timoshenko with shear deformation in 2D, use:
    # elemTypeB22 = mesh.ElemType(elemCode=B22)

    # part.setElementType(regions=(part.sets['BeamEdge'],), elemTypes=(elemTypeB22,))
    part.generateMesh()

    match solutionMethod:
        case "implicit":
            model.DisplacementBC(name='Bot', createStepName='Step-1',
                                region=assembly.sets['BotEnd'], u1=0.0, u2=-U, ur3=0.0)
            model.DisplacementBC(name='Top', createStepName='Step-1',
                                region=assembly.sets['TopEnd'], u1=0.0, u2=U, ur3=0.0)        
        case "explicit":
            model.SmoothStepAmplitude(name='Amp', timeSpan=TOTAL,
                                      data=((0.0, 0.0), (tMax, 1.0)))
            model.DisplacementBC(name='Bot', createStepName='Step-1',
                                region=assembly.sets['BotEnd'], u1=0.0, u2=-U, ur3=0.0, amplitude='Amp')
            model.DisplacementBC(name='Top', createStepName='Step-1',
                                region=assembly.sets['TopEnd'], u1=0.0, u2=U, ur3=0.0, amplitude='Amp')        

    # --- Job ---
    job = mdb.Job(name='BeamJob', model='BeamModel', description='Clean beam script with explicit B21 and outputs')
    job.submit(consistencyChecking=OFF)
    job.waitForCompletion()

    # --- Postprocessing ---
    odb_path = 'BeamJob.odb'
    odb = session.openOdb(name=odb_path)

    # ---------------- Energy ratio check (for Explicit Dynamics) ---------------
    if solutionMethod == "explicit":
        # Extract energy data from the ODB
        xy_allke = session.XYDataFromHistory(
            name='ALLKE_vs_Time',
            odb=odb,
            outputVariableName='Kinetic energy: ALLKE for Whole Model',
            steps=('Step-1',)
        )

        xy_allie = session.XYDataFromHistory(
            name='ALLIE_vs_Time',
            odb=odb,
            outputVariableName='Internal energy: ALLIE for Whole Model',
            steps=('Step-1',)
        )

        # Compute ratio at each time point
        time_ke, ke_vals = zip(*xy_allke.data)
        time_ie, ie_vals = zip(*xy_allie.data)

        ratios = [ke/ie if ie > 0 else 0 for ke, ie in zip(ke_vals, ie_vals)]

        # Print max ratio
        max_ratio = max(ratios)
        print(f"Max KE/IE ratio: {max_ratio:.4f}")
        if max_ratio < 0.05:
            print("Analysis is quasi-static (KE/IE < 5%).")
        else:
            print("Dynamic effects are significant (increase step time or apply mass scaling).")
    # --------------------------------------------------------------------------

    # Initialize
    time_u = []
    time_rf_sum = []
    failed_elements = np.array([], dtype=int)

    # Build a dictionary for node coordinates
    instance = odb.rootAssembly.instances['BEAMWIRE-1']
    node_coords = {node.label: node.coordinates for node in instance.nodes}
    element_nodes = {elem.label: elem.connectivity for elem in instance.elements}

    # Loop through all frames in the step
    for frame in odb.steps['Step-1'].frames:
        time = frame.frameValue
        # Displacement field
        u_field = frame.fieldOutputs['U']  
        u_subset = u_field.getSubset(region=odb.rootAssembly.nodeSets['TOPEND'])
        # Reaction force vector
        rf_field = frame.fieldOutputs['RF']  
        rf_subset = rf_field.getSubset(region=odb.rootAssembly.nodeSets['TOPEND'])
        
        # Extract U2 displacement for the first node in the set
        idx = 1  # idx = 0 for U1, idx = 1 for U2
        time_u.append((time, u_subset.values[0].data[idx]))

        # Sum RF2 (component 2) for all nodes in the set
        idx = 1  # idx = 0 for RF1, idx = 1 for RF2
        total_rf2 = sum([v.data[idx] for v in rf_subset.values])  # Use list comprehension
        time_rf_sum.append((time, total_rf2))

        # Find new failures while preserving order
        statusField = frame.fieldOutputs['STATUS']    
        current_failed_elements = [value.elementLabel for value in statusField.values if value.data == 0]
        new_failed_elements = [elem for elem in current_failed_elements if elem not in failed_elements]
        failed_elements = np.append(failed_elements, new_failed_elements)

    # Save broken edges to a text file
    if len(failed_elements) < 1:
        print("No broken elements detected.")
        output = np.array([[0, 0, 0.0, 0.0, 0.0, -1]])
    else:   
        broken_node_labels = np.array([element_nodes[failed_element] for failed_element in failed_elements])
        broken_coords = np.array([np.mean(np.array([node_coords[node] for node in broken_nodes]), axis=0) 
                                    for broken_nodes in broken_node_labels])
        output = np.hstack((broken_node_labels, broken_coords, failed_elements.reshape(-1,1)-1))
    np.savetxt(f'{resultDir}/broken-edges.csv', output, fmt='%g', delimiter=', ')

    # Extract values aligned by time 
    t_u, u_vals = zip(*time_u)
    t_f, f_vals = zip(*time_rf_sum)
    
    fu_pairs = [(u, f) for (u, f) in zip(u_vals, f_vals)]
    xy_fu = session.XYData(
        name='Force',
        data=fu_pairs  # list of (x=u, y=F) float pairs
    )

    # Render beam profiles in viewport
    thickness_scale = 4
    viewport = session.viewports['Viewport: 1']
    viewport.odbDisplay.basicOptions.setValues(beamScaleFactor=thickness_scale)
    viewport.odbDisplay.basicOptions.setValues(renderBeamProfiles=ON)
    viewport.odbDisplay.basicOptions.setValues(bcDisplay=OFF)

    # Write CSV
    fileName = f'{resultDir}/force-displacement.csv'
    session.writeXYReport(
        fileName=fileName,
        appendMode=OFF,
        xyData=(xy_fu,)
    )

    print(f"Force–displacement curve created as 'Force_vs_Displacement' and exported to '{fileName}.csv'.")
    odb.close()

    # Move ODB to result directory
    shutil.move(odb_path, f"{resultDir}/{odb_path}")

if __name__ == '__main__':
    
    sizes = [12.5, 3.125]
    size = sizes[0]
    relative_density = 0.15
    meshType = "triangle"
    beam_length = get_beam_length(meshType, size)
    beam_thickness = get_beam_thickness(meshType, beam_length, relative_density)
    Nbc = 2
    E_s = 210e3
    nu_s = 0.3
    eps_0s = 0.001              
    sigma_0s = 600
    eps_f = 0.05
    # N = 0.10
    tMax = [1e5, 1e6][1]
    gamma_bar = 50.0
    nSteps = 100
    U = 2.0*beam_length
    divisions = 1    
    # solutionMethod = ["implicit", "explicit"][0]
    
    print(f"Beam length:     l   = {beam_length:1.3f}")
    print(f"Beam thickness:  t   = {beam_thickness:1.3f}")
    print(f"Slenderness:     l/t = {beam_length/beam_thickness:1.3f}")

    meshDir = "/work3/mtaho/PhD/LatOpt/res/EPFM/unitCell/"
    meshName = f"{meshType}-indices-Nbc-{Nbc}-size-{size}.npy"

    for N in [0.10, 0.20, 0.33]:
        for solutionMethod in ["explicit"]:
            resultDir = f"res/{solutionMethod}-N-{N:1.2f}-tMax-{tMax:1.0f}"
            create_beam_model(beam_length, beam_thickness, E_s, nu_s, eps_0s, sigma_0s, eps_f,
                              N, tMax, gamma_bar, nSteps, U, divisions,
                              meshType, meshName, solutionMethod, resultDir)

    


