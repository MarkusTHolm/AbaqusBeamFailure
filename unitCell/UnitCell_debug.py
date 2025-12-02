import numpy as np

# --- Postprocessing ---
odb_path = 'BeamJob.odb'
odb = session.openOdb(name=odb_path)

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

    # Print failed elements
    statusField = frame.fieldOutputs['STATUS']
    
    current_failed_elements = [value.elementLabel for value in statusField.values if value.data == 0]

    # Find new failures while preserving order
    new_failed_elements = [elem for elem in current_failed_elements if elem not in failed_elements]
    failed_elements = np.append(failed_elements, new_failed_elements)

    print(f"Newly failed elements at frame {frame.frameId}: {new_failed_elements}")

# Save broken edges to a text file
broken_node_labels = np.array([element_nodes[failed_element] for failed_element in failed_elements])
broken_coords = np.array([np.mean(np.array([node_coords[node] for node in broken_nodes]), axis=0) 
                                  for broken_nodes in broken_node_labels])
print("Broken node labels: \n", broken_node_labels)
print("Broken node coordinates: \n", broken_coords)
output = np.hstack((broken_node_labels, broken_coords, failed_elements.reshape(-1,1)-1))
np.savetxt('./BeamJob/broken-edges.csv', output, fmt='%g', delimiter=', ')

print("All failed elements:", np.array2string(failed_elements-1, separator=', '))