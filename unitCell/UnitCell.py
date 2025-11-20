from abaqus import *
from abaqusConstants import *
from abaqus import mdb, session
import regionToolset
import mesh
import visualization
import numpy as np

def get_beam_length(meshType, size):
    match meshType:
        case "triangle":
            beam_length = size
    return beam_length

def get_beam_thickness(meshType, beam_length, density):
    match meshType:
        case "triangle":
            A = 2*np.sqrt(3)
    beam_thickness = beam_length*density/A
    return beam_thickness

def create_beam_model(beam_length, beam_thickness, E_s, nu_s, eps_0s, 
                      sigma_0s, eps_f, N, gamma_bar, nSteps, U, divisions,
                      meshType, meshName):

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
    e_all   = part.edges[:]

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
    material.Density(table=((1.0, ), ))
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
    # If large rotations expected, enable geometric nonlinearity:
    # model.StaticStep(name='Step-1', previous='Initial', nlgeom=ON)
    # model.StaticStep(name='Step-1', previous='Initial', nlgeom=ON, stabilizationMagnitude=1e-6)
    model.ExplicitDynamicsStep(name='Step-1', previous='Initial', nlgeom=ON)
    # model.StaticStep(name='Step-1', previous='Initial', nlgeom=ON,
    #                  initialInc=1e-9, minInc=1e-9, maxInc=1/nSteps, maxNumInc=int(1e6))

    # Output requests
    model.fieldOutputRequests['F-Output-1'].setValues(variables=('S','SF','U','UR','LE','PE'))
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

    # --- BCs and Loads ---
    # Clamp at left end (u1=u2=ur3=0)
    model.DisplacementBC(name='BC-1', createStepName='Step-1',
                        region=assembly.sets['BotEnd'], u1=0.0, u2=-U, ur3=0.0)

    # Point load at right end along +X
    model.DisplacementBC(name='Load-1', createStepName='Step-1',
                        region=assembly.sets['TopEnd'], u1=0.0, u2=U, ur3=0.0)
    # --- Job ---
    job = mdb.Job(name='BeamJob', model='BeamModel', description='Clean beam script with explicit B21 and outputs')
    job.submit(consistencyChecking=OFF)
    job.waitForCompletion()

    # --- Postprocessing ---
    odb_path = 'BeamJob.odb'
    odb = session.openOdb(name=odb_path)

    # Access sets created at assembly level.
    root_asm = odb.rootAssembly

    # Get node labels dynamically
    top_node_label = assembly.sets['TopEnd'].nodes[0].label
    bot_node_label = assembly.sets['BotEnd'].nodes[0].label

    # Build outputVariableName dynamically
    rf1_name = f"Reaction force: RF2 at Node {top_node_label} in NSET TOPEND"
    u1_name  = f"Spatial displacement: U2 at Node {bot_node_label} in NSET BOTEND"

    xy_rf1 = session.XYDataFromHistory(
        name='RF2_vs_Time',
        odb=odb,
        outputVariableName=rf1_name,
        steps=('Step-1',)
    )

    xy_u1 = session.XYDataFromHistory(
        name='U2_vs_Time',
        odb=odb,
        outputVariableName=u1_name,
        steps=('Step-1',),
    )

    # Extract values aligned by time 
    t_u, u_vals = zip(*xy_u1.data)
    t_f, f_vals = zip(*xy_rf1.data)
    fu_pairs = [(u, f) for (u, f) in zip(u_vals, f_vals)]
    xy_fu = session.XYData(
        name='Force',
        data=fu_pairs  # list of (x=u, y=F) float pairs
    )

    # Write CSV
    fileName = f'force_displacement_{N:1.2f}.csv'
    session.writeXYReport(
        fileName=fileName,
        appendMode=OFF,
        xyData=(xy_fu,)
    )

    thickness_scale = 4
    viewport = session.viewports['Viewport: 1']
    viewport.odbDisplay.basicOptions.setValues(beamScaleFactor=thickness_scale)
    viewport.odbDisplay.basicOptions.setValues(renderBeamProfiles=ON)
    viewport.odbDisplay.basicOptions.setValues(bcDisplay=OFF)

    print(f"Force–displacement curve created as 'Force_vs_Displacement' and exported to '{fileName}'.")
    odb.close()

if __name__ == '__main__':
    
    sizes = [12.5e-3, 3.125e-3]
    size = sizes[0]
    density = 0.15
    meshType = "triangle"
    beam_length = get_beam_length(meshType, size)
    beam_thickness = get_beam_thickness(meshType, beam_length, density)
    Nbc = 2
    E_s = 10000.0           
    nu_s = 0.3
    eps_0s = 0.001              
    sigma_0s = 1
    eps_f = 0.1
    N = 0.33
    gamma_bar = 50.0
    nSteps = 10000
    U = 2*beam_length
    divisions = 10    

    meshDir = "/work3/mtaho/PhD/LatOpt/res/EPFM/unitCell/"
    meshName = f"{meshType}-indices-Nbc-{Nbc}-size-{size}.npy"

    create_beam_model(beam_length, beam_thickness, E_s, nu_s, eps_0s, sigma_0s, eps_f,
                      N, gamma_bar, nSteps, U, divisions,
                      meshType, meshName)

    


