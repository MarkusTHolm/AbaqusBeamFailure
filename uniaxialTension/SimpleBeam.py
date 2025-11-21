from abaqus import *
from abaqusConstants import *
from abaqus import mdb, session
import regionToolset
import mesh
import visualization
import step
import numpy as np
from pprint import pprint


def build_output_name(variable, node_label, nset_name):
    if variable.startswith('RF'):
        return f"Reaction force: {variable} at Node {node_label} in NSET {nset_name}"
    elif variable.startswith('U'):
        return f"Spatial displacement: {variable} at Node {node_label} in NSET {nset_name}"
    else:
        raise ValueError("Unsupported variable type")


def create_beam_model(beam_length, E_s, nu_s, eps_0s, sigma_0s, 
                      eps_f, N, gamma_bar, nSteps, tMax, solutionMethod):
    
    # Create model
    model = mdb.Model(name='BeamModel')
    
    # --- Geometry ---
    sketch = model.ConstrainedSketch(name='BeamSketch', sheetSize=200.0)
    sketch.Line(point1=(0.0, 0.0), point2=(beam_length, 0.0))
    part = model.Part(name='BeamWire', dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)
    part.BaseWire(sketch=sketch)
    del model.sketches['BeamSketch']

    # --- Sets (on the part) ---
    # Use findAt with points on geometry; z=0 is fine in 2D planar
    v_start = part.vertices.findAt((( 0.0, 0.0, 0.0),))
    v_end   = part.vertices.findAt((( beam_length, 0.0, 0.0),))
    e_all   = part.edges[:]

    part.Set(name='StartVertex', vertices=v_start)
    part.Set(name='EndVertex',   vertices=v_end)
    part.Set(name='BeamEdge',    edges=e_all)

    # --- Material & Section ---
    strains = np.linspace(0.0, eps_f, 1000)
    stresses = sigma_0s*( 1 + (strains/eps_0s)**N )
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

    profile = model.RectangularProfile(name='Profile-1', a=0.1, b=0.1)
    section = model.BeamSection(name='Section-1',
                                material='Steel',
                                profile='Profile-1',
                                integration=DURING_ANALYSIS,
                                poissonRatio=nu_s)
    part.SectionAssignment(region=part.sets['BeamEdge'], sectionName='Section-1')

    # Beam local axis orientation; n1 must not be parallel to the beam tangent
    part.assignBeamSectionOrientation(method=N1_COSINES, n1=(0.0, 0.0, -1.0),
                                      region=part.sets['BeamEdge'])

    # --- Assembly ---
    assembly = model.rootAssembly
    assembly.DatumCsysByDefault(CARTESIAN)
    instance = assembly.Instance(name='BeamWire-1', part=part, dependent=ON)

    # Instance-level sets (propagated from part sets)
    assembly.Set(name='FixEnd',   vertices=instance.sets['StartVertex'].vertices)
    assembly.Set(name='LoadEnd',  vertices=instance.sets['EndVertex'].vertices)
    assembly.Set(name='BeamEdge', edges=instance.sets['BeamEdge'].edges)

    # --- Step ---
    match solutionMethod:
        case "implicit":
            model.StaticStep(name='Step-1', previous='Initial', # nlgeom=ON,
                             initialInc=1e-3, minInc=1e-09, maxInc=1/nSteps, maxNumInc=10000)
        case "explicit":
            model.ExplicitDynamicsStep(name='Step-1', previous='Initial', nlgeom=OFF,
                                       timePeriod=tMax)

    # --- Output requests ---
    # modelObj.FieldOutputRequest(
    pprint(vars(model))

    model.fieldOutputRequests['F-Output-1'].setValues(variables=('S','SF','U','UR','LE','PE'))
    model.HistoryOutputRequest(name='H-ReactFix', createStepName='Step-1',
                               variables=('RF1','RF2','RM3'),
                               region=assembly.sets['FixEnd'])
    model.HistoryOutputRequest(name='H-DispTip', createStepName='Step-1',
                               variables=('U1','U2','UR3'),
                               region=assembly.sets['LoadEnd'])
    
    # --- Mesh ---
    # Seed and assign element type explicitly (2D beam)
    part.seedPart(size=0.1*beam_length, deviationFactor=0.1, minSizeFactor=0.1)

    # part.setElementType(regions=(part.sets['BeamEdge'].edges,),
    #                     elemTypes=(mesh.ElemType(elemCode=B22),))
    part.generateMesh()

    # --- BCs and Loads ---
    # Clamp at left end (u1=u2=ur3=0)
    model.DisplacementBC(name='BC-1', createStepName='Initial',
                        region=assembly.sets['FixEnd'], u1=0.0, u2=0.0, ur3=0.0)

    # Point load at right end along +X    
    match solutionMethod:
        case "implicit":
            model.DisplacementBC(name='Load-1', createStepName='Step-1',
                                 region=assembly.sets['LoadEnd'],
                                 u1=0.2*beam_length, u2=0.0, ur3=0.0)
        case "explicit":
            model.SmoothStepAmplitude(name='Amp-1', timeSpan=TOTAL,
                                    data=((0.0, 0.0), (tMax, 1.0)))
            model.DisplacementBC(name='Load-1', createStepName='Step-1',
                                 region=assembly.sets['LoadEnd'], 
                                 u1=0.2*beam_length, u2=0.0, ur3=0.0,
                                 amplitude='Amp-1')

    # --- Job ---
    job = mdb.Job(name='BeamJob', model='BeamModel')
    job.submit(consistencyChecking=OFF)
    job.waitForCompletion()

    # --- Postprocessing ---
    odb_path = 'BeamJob.odb'
    odb = session.openOdb(name=odb_path)

    # Access sets created at assembly level.
    root_asm = odb.rootAssembly

    # Get node labels dynamically
    fix_node_label = assembly.sets['FixEnd'].nodes[0].label
    load_node_label = assembly.sets['LoadEnd'].nodes[0].label

    # Build outputVariableName dynamically
    rf1_name = f"Reaction force: RF1 at Node {fix_node_label} in NSET FIXEND"
    u1_name  = f"Spatial displacement: U1 at Node {load_node_label} in NSET LOADEND"

    xy_rf1 = session.XYDataFromHistory(
        name='RF1_vs_Time',
        odb=odb,
        outputVariableName=rf1_name,
        steps=('Step-1',)
    )

    xy_u1 = session.XYDataFromHistory(
        name='U1_vs_Time',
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

    # ---------------- Energy ratio check ---------------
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
    # -----------------------------------------------

    thickness_scale = 2
    viewport = session.viewports['Viewport: 1']
    viewport.odbDisplay.basicOptions.setValues(beamScaleFactor=thickness_scale)
    viewport.odbDisplay.basicOptions.setValues(renderBeamProfiles=ON)
    viewport.odbDisplay.basicOptions.setValues(bcDisplay=OFF)

    # Write CSV
    fileName = f'force-displacement-{solutionMethod}-N-{N:1.2f}.csv'
    session.writeXYReport(
        fileName=fileName,
        appendMode=OFF,
        xyData=(xy_fu,)
    )

    print(f"Force–displacement curve created as 'Force_vs_Displacement' and exported to '{fileName}.csv'.")
    odb.close()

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
    tMax = 10000.0
    solutionMethod = ["implicit", "explicit"][1]

    for N in [0.1, 0.2, 0.33]:
        create_beam_model(beam_length, E_s, nu_s, eps_0s, sigma_0s, 
                          eps_f, N, gamma_bar, nSteps, tMax, solutionMethod)

    


