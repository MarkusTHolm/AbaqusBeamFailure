from abaqus import *
from abaqusConstants import *
from abaqus import mdb, session
import regionToolset
import mesh
import visualization
import numpy as np


def build_output_name(variable, node_label, nset_name):
    if variable.startswith('RF'):
        return f"Reaction force: {variable} at Node {node_label} in NSET {nset_name}"
    elif variable.startswith('U'):
        return f"Spatial displacement: {variable} at Node {node_label} in NSET {nset_name}"
    else:
        raise ValueError("Unsupported variable type")


def create_beam_model(beam_length, E_s, nu_s, eps_0s, sigma_0s, eps_f, N, gamma_bar, nsteps):
    model = mdb.Model(name='BeamModel')

    # --- Geometry ---
    sketch = model.ConstrainedSketch(name='BeamSketch', sheetSize=200.0)
    sketch.Line(point1=(0.0, 0.0), point2=(beam_length, 0.0))
    part = model.Part(name='BeamWire', dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)


    connectivity = np.array([[0, 3],
                             [3, 2],
                             [2, 1],
                             [1, 0]])
    nodes = np.array([[0.0, 0.0],
                      [beam_length, 0.0],
                      [beam_length, beam_length],
                      [0.0, beam_length]])

    wires = []
    for i, j in connectivity:
        wires.append((nodes[i], nodes[j]))
    part.WirePolyLine(points=wires, mergeWire=ON)


    # # --- Sets (on the part) ---
    # # Use findAt with points on geometry; z=0 is fine in 2D planar
    # v_start = part.vertices.findAt((( 0.0, 0.0, 0.0),))
    # v_end   = part.vertices.findAt((( beam_length, 0.0, 0.0),))
    # e_all   = part.edges[:]

    # part.Set(name='StartVertex', vertices=v_start)
    # part.Set(name='EndVertex',   vertices=v_end)
    # part.Set(name='BeamEdge',    edges=e_all)

    # # --- Material & Section ---
    # strains = np.linspace(0.0, eps_f, 100)
    # stresses = sigma_0s*( 1 + (strains/eps_0s)**N )
    # powerLawTable = tuple(zip(stresses, strains))

    # gamma_0 = (sigma_0s**2*beam_length)/E_s*gamma_bar
    # material = model.Material(name='Steel')
    # material.Elastic(table=((E_s, nu_s), ))
    # material.Plastic(table=powerLawTable,
    #                 hardening=ISOTROPIC)
    # material.DuctileDamageInitiation(table=((0.1, 0.0, 0.0), ))
    # material.ductileDamageInitiation.DamageEvolution(type=ENERGY, 
    #                                                 table=((gamma_0, ), ))

    # profile = model.RectangularProfile(name='Profile-1', a=0.1, b=0.1)
    # section = model.BeamSection(name='Section-1',
    #                             material='Steel',
    #                             profile='Profile-1',
    #                             integration=DURING_ANALYSIS,
    #                             poissonRatio=nu_s)
    # part.SectionAssignment(region=part.sets['BeamEdge'], sectionName='Section-1')

    # # Beam local axis orientation; n1 must not be parallel to the beam tangent
    # part.assignBeamSectionOrientation(method=N1_COSINES, n1=(0.0, 0.0, -1.0),
    #                                   region=part.sets['BeamEdge'])

    # # --- Assembly ---
    # assembly = model.rootAssembly
    # assembly.DatumCsysByDefault(CARTESIAN)
    # instance = assembly.Instance(name='BeamWire-1', part=part, dependent=ON)

    # # Instance-level sets (propagated from part sets)
    # assembly.Set(name='FixEnd',   vertices=instance.sets['StartVertex'].vertices)
    # assembly.Set(name='LoadEnd',  vertices=instance.sets['EndVertex'].vertices)
    # assembly.Set(name='BeamEdge', edges=instance.sets['BeamEdge'].edges)

    # # --- Step ---
    # # If large rotations expected, enable geometric nonlinearity:
    # # model.StaticStep(name='Step-1', previous='Initial', nlgeom=ON)
    # model.StaticStep(name='Step-1', previous='Initial',
    #                 initialInc=1e-3, minInc=1e-09, maxInc=1/nSteps, maxNumInc=10000)

    # # Output requests
    # model.fieldOutputRequests['F-Output-1'].setValues(variables=('S','SF','U','UR','LE','PE'))
    # model.HistoryOutputRequest(name='H-ReactFix', createStepName='Step-1',
    #                            variables=('RF1','RF2','RM3'),
    #                            region=assembly.sets['FixEnd'])
    # model.HistoryOutputRequest(name='H-DispTip', createStepName='Step-1',
    #                            variables=('U1','U2','UR3'),
    #                            region=assembly.sets['LoadEnd'])

    # # --- Mesh ---
    # # Seed and assign element type explicitly (2D beam)
    # part.seedPart(size=0.1*beam_length, deviationFactor=0.1, minSizeFactor=0.1)

    # elemTypeB22 = mesh.ElemType(elemCode=B22)  # Timoshenko with shear deformation in 2D, use:
    # # elemTypeB22 = mesh.ElemType(elemCode=B22)

    # # part.setElementType(regions=(part.sets['BeamEdge'],), elemTypes=(elemTypeB22,))
    # part.generateMesh()

    # # --- BCs and Loads ---
    # # Clamp at left end (u1=u2=ur3=0)
    # model.DisplacementBC(name='BC-1', createStepName='Initial',
    #                     region=assembly.sets['FixEnd'], u1=0.0, u2=0.0, ur3=0.0)

    # # Point load at right end along +X
    # model.DisplacementBC(name='Load-1', createStepName='Step-1',
    #                     region=assembly.sets['LoadEnd'], u1=0.2*beam_length, u2=0.0, ur3=0.0)

    # # --- Job ---
    # job = mdb.Job(name='BeamJob', model='BeamModel', description='Clean beam script with explicit B21 and outputs')
    # job.submit(consistencyChecking=OFF)
    # job.waitForCompletion()


    # # --- Postprocessing ---
    # odb_path = 'BeamJob.odb'
    # odb = session.openOdb(name=odb_path)

    # # Access sets created at assembly level.
    # root_asm = odb.rootAssembly


    # # Get node labels dynamically
    # fix_node_label = assembly.sets['FixEnd'].nodes[0].label
    # load_node_label = assembly.sets['LoadEnd'].nodes[0].label

    # # Build outputVariableName dynamically
    # rf1_name = f"Reaction force: RF1 at Node {fix_node_label} in NSET FIXEND"
    # u1_name  = f"Spatial displacement: U1 at Node {load_node_label} in NSET LOADEND"

    # xy_rf1 = session.XYDataFromHistory(
    #     name='RF1_vs_Time',
    #     odb=odb,
    #     outputVariableName=rf1_name,
    #     steps=('Step-1',)
    # )

    # xy_u1 = session.XYDataFromHistory(
    #     name='U1_vs_Time',
    #     odb=odb,
    #     outputVariableName=u1_name,
    #     steps=('Step-1',),
    # )

    # # Extract values aligned by time 
    # t_u, u_vals = zip(*xy_u1.data)
    # t_f, f_vals = zip(*xy_rf1.data)
    # fu_pairs = [(u, f) for (u, f) in zip(u_vals, f_vals)]
    # xy_fu = session.XYData(
    #     name='Force',
    #     data=fu_pairs  # list of (x=u, y=F) float pairs
    # )

    # # Write CSV
    # fileName = f'force_displacement_{N:1.2f}.csv'
    # session.writeXYReport(
    #     fileName=fileName,
    #     appendMode=OFF,
    #     xyData=(xy_fu,)
    # )

    # print("Force–displacement curve created as 'Force_vs_Displacement' and exported to 'force_displacement.csv'.")
    # odb.close()

if __name__ == '__main__':

    beam_length = 10.0  # Length of the beam
    E_s = 10000.0
    nu_s = 0.3
    eps_0s = 0.001
    sigma_0s = 1
    eps_f = 0.1
    N = 0.1
    gamma_bar = 50.0
    nSteps = 200

    for N in [0.1, 0.2, 0.33]:
        create_beam_model(beam_length, E_s, nu_s, eps_0s, sigma_0s, eps_f, N, gamma_bar, nSteps)

    


