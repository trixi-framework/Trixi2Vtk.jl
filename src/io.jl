# Check if file is a data file
function is_solution_restart_file(filename::String)
  # Open file for reading
  h5open(filename, "r") do file
    # If attribute "mesh_file" exists, this must be a data file
    return haskey(attributes(file), "mesh_file")
  end
end


# Use data file to extract mesh filename from attributes
function extract_mesh_filename(filename::String)
  # Open file for reading
  h5open(filename, "r") do file
    # Extract filename relative to data file
    mesh_file = read(attributes(file)["mesh_file"])

    return joinpath(dirname(filename), mesh_file)
  end
end


function extract_mesh_information(mesh::TreeMesh)
  center_level_0 = mesh.tree.center_level_0
  length_level_0 = mesh.tree.length_level_0

  coordinates = mesh.tree.coordinates[:, Trixi.leaf_cells(mesh.tree)]
  levels = mesh.tree.levels[Trixi.leaf_cells(mesh.tree)]

  return coordinates, levels, center_level_0, length_level_0
end


# Read in data file and return all relevant information
function read_datafile(filename::String, mesh)
  # Open file for reading
  h5open(filename, "r") do file
    # Extract basic information
    n_elements = read(attributes(file)["n_elements"])
    n_variables = read(attributes(file)["n_vars"])
    time = read(attributes(file)["time"])

    # Determine the shape of the nodal data of one element. `DGMultiMesh` stores all nodal
    # data as `(dof_per_elem, n_elements)` arrays independent of the number of dimensions.
    if mesh isa DGMultiMesh
      _, polydeg = read_dgmulti_element_type_polydeg(file)
      n_nodes = maximum(polydeg) + 1
      node_dims = (read(attributes(file)["dof_per_elem"]),)
    else
      ndims_ = read(attributes(file)["ndims"])
      @assert ndims_ == 2 || ndims_ == 3 "Only 2D and 3D data supported"
      n_nodes = read(attributes(file)["polydeg"]) + 1
      node_dims = ntuple(_ -> n_nodes, ndims_)
    end

    # Extract labels for legend
    labels = Array{String}(undef, 1, n_variables)
    for v = 1:n_variables
      labels[1, v] = read(attributes(file["variables_$v"])["name"])
    end

    # Extract data arrays
    data = Array{Float64}(undef, node_dims..., n_elements, n_variables)
    for v = 1:n_variables
      vardata = read(file["variables_$v"])
      # `vec` since `DGMultiMesh` stores the data as `(dof_per_elem, n_elements)` arrays
      @views data[.., v][:] .= vec(vardata)
    end

    # Extract element variable arrays
    element_variables = Dict{String, Union{Vector{Float64}, Vector{Int}}}()
    index = 1
    while haskey(file, "element_variables_$index")
      varname = read(attributes(file["element_variables_$index"])["name"])
      element_variables[varname] = read(file["element_variables_$index"])
      index +=1
    end

    # Extract node variable arrays
    node_variables = Dict{String, Union{Array{Float64}, Array{Int}}}()
    index = 1
    while haskey(file, "node_variables_$index")
      varname = read(attributes(file["node_variables_$index"])["name"])
      nodedata = read(file["node_variables_$index"])
      if mesh isa DGMultiMesh
        nodedata = reshape(nodedata, node_dims..., n_elements)
      end
      node_variables[varname] = nodedata
      index +=1
    end

    return labels, data, n_elements, n_nodes, element_variables, node_variables, time
  end
end

# Read the element type and polynomial degree from a DGMulti mesh or solution file.
# For a `TensorProductWedge`, the polynomial degree is a tuple `(polydeg_tri, polydeg_line)`.
function read_dgmulti_element_type_polydeg(file)
  etype = Trixi.get_element_type_from_string(read(attributes(file)["element_type"]))()

  if etype isa Trixi.Wedge && haskey(attributes(file), "polydeg_tri")
    polydeg = (read(attributes(file)["polydeg_tri"]), read(attributes(file)["polydeg_line"]))
  else
    polydeg = read(attributes(file)["polydeg"])
  end

  return etype, polydeg
end

# Reconstruct the `basis` (a `RefElemData`) from information in `meshfile` for `DGMultiMesh`.
# For other mesh types, the basis is not needed.
load_basis(meshfile, mesh) = nothing

function load_basis(meshfile, ::DGMultiMesh)
  etype, polydeg, approximation_type_str = h5open(meshfile, "r") do file
    etype, polydeg = read_dgmulti_element_type_polydeg(file)

    # The approximation type (e.g., `SBP()`) determines the solution nodes. It is stored in
    # mesh files written by Trixi.jl v0.18.6 and later. Older mesh files do not contain this
    # information, in which case we assume the old default `Polynomial()` approximation.
    if haskey(attributes(file), "approximation_type")
      approximation_type_str = read(attributes(file)["approximation_type"])
    else
      approximation_type_str = nothing
    end

    return etype, polydeg, approximation_type_str
  end

  # Special treatment required for the `TensorProductWedge` element type,
  # which is a tensor product of a triangle and a line, 
  # which may have different polynomial degrees. 
  # In this case, we need to construct the basis for the triangle and line separately and
  # then combine them into a tensor product basis.
  # Visualization is done withVTK Lagrange cells of the same degree as the solution,
  # using StartUpDG's plotting nodes `rd.rstp` and the interpolation matrix `rd.Vp`
  # (see `plotting_interpolation_matrix`).
  # Thus, we need to set `Nplot` to the polynomial degree.
  # Otherwise, StartUpDG's default (`Nplot = 10`) would result in an inconsistent VTK cell connectivity.
  if polydeg isa NTuple{2}
    factor_a = Trixi.RefElemData(Trixi.StartUpDG.Tri(), Trixi.Polynomial(), polydeg[1];
                                 Nplot = polydeg[1])
    factor_b = Trixi.RefElemData(Trixi.StartUpDG.Line(), Trixi.Polynomial(), polydeg[2];
                                 Nplot = polydeg[2])

    return Trixi.RefElemData(etype, Trixi.TensorProductWedge(factor_a, factor_b))
  else
    # Use old default `Polynomial()` approximation if no approximation type is specified in the mesh file.
    if approximation_type_str === nothing
      approximation_type = Trixi.Polynomial()
    else
      approximation_type = Trixi.get_approximation_type_from_string(approximation_type_str)
    end

    return Trixi.RefElemData(etype, approximation_type, polydeg; Nplot = polydeg)
  end
end
