using Test: @test_nowarn, @test, @test_throws, @testset
using Downloads: download
using Trixi
using Trixi2Vtk
using ReadVTK


# Leading zeros will always be "000" since we have restricted Trixi.jl to 0.9+
const LEADING_ZEROS = "000"


function run_trixi(elixir; kwargs...)
  # evaluate examples in the scope of the module they're called from
  trixi_include(@__MODULE__, elixir; kwargs...)
end


"""
    get_reference_file(filename, remotename; head="main", output_directory=".", force=false)

Retrieve a reference file from the
[`Trixi2Vtk_reference_files` repository](https://github.com/trixi-framework/Trixi2Vtk_reference_files)
at commit/branch `head` and store it in the `output_directory`. If the file already
exists locally, do not download the file again unless `force` is true.
Provide the `remotename` because the file structure in the `Trixi2Vtk_reference_files` repository
is different than what will be created locally. Return the local path to the downloaded file.
"""
function get_reference_file(filename, remotename; head="main", output_directory=".", force=false)
  filepath = joinpath(output_directory, filename)
  if !isfile(filepath) || force
    url = ("https://github.com/trixi-framework/Trixi2Vtk_reference_files/raw/"
           * head
           * "/reference_files/"
           * remotename)

    download(url, filepath)
  end

  return filepath
end

# Commit in the reference file repository for which the test files will be downloaded
# Note: The purpose of using a specific commit hash (instead of `main`) is to be able to tie a given
#       version of Trixi2Vtk to a specific version of the test file repository. This way, also tests
#       for older Trixi2Vtk releases should continue to work.
const TEST_REFERENCE_COMMIT = "dbf2d40da1670e45d974de5e3794d49f6194e4fb"

# Local folder to store downloaded reference files. If you change this, also adapt `../.gitignore`!
const TEST_REFERENCE_DIR = "reference_files"


get_test_reference_file(filename, remotename) = get_reference_file(filename, remotename,
                                                                   head=TEST_REFERENCE_COMMIT,
                                                                   output_directory=TEST_REFERENCE_DIR)


# Start with a clean environment: remove reference file directory if it exists
isdir(TEST_REFERENCE_DIR) && rm(TEST_REFERENCE_DIR, recursive=true)
mkpath(TEST_REFERENCE_DIR)


"""
     compare_cell_data(out_filename, ref_filename; atol=500*eps(), rtol=sqrt(eps()))

Test values from the VTK file header and actual (possibly interpolated) cell data. Uses
`out_filename` created during testing and compares against `ref_filename` that comes
from the
[`Trixi2Vtk_reference_files` repository](https://github.com/trixi-framework/Trixi2Vtk_reference_files).
"""
function compare_cell_data(out_filename, ref_filename; atol=500*eps(), rtol=sqrt(eps()))
  ref_vtk = VTKFile(ref_filename)
  vtk = VTKFile(out_filename)

  # Compare header information
  @test vtk.byte_order == ref_vtk.byte_order
  @test vtk.compressor == ref_vtk.compressor
  @test vtk.file_type == ref_vtk.file_type
  @test vtk.version == ref_vtk.version

  # check that the number of cells and points match
  @test vtk.n_cells == ref_vtk.n_cells
  @test vtk.n_points == ref_vtk.n_points

  # Compare data information

  # extract the data sets
  out_cell_data = get_cell_data(vtk)
  ref_cell_data = get_cell_data(ref_vtk)

  # check that the number of variables and their names match
  @test length(out_cell_data.names) == length(ref_cell_data.names)
  @test out_cell_data.names == ref_cell_data.names

  # Note!!
  # Occasionally, for the last equation variable there is an issue
  # that the size of the data extracted with
  # [`ReadVTK.jl`](https://github.com/trixi-framework/ReadVTK.jl)
  # is one byte larger than expected. Somehow this is related to
  # the zlib format and/or how
  # [`WriteVTK.jl`](https://github.com/jipolanco/WriteVTK.jl) created
  # the file in the first place. Even though there is this access error,
  # the `vtu` file is valid and can be used with ParaView or VisIt without issue.
  # Therefore, we check all the variable data except for the last one,
  # unless the file only has a single variable stored as cell data.
  eqn_check_number = length(ref_cell_data.names) == 1 ? length(ref_cell_data.names) : length(ref_cell_data.names)-1

  # check that the actual plot data is (approximately) the same
  for i in 1:eqn_check_number
    variable_name = ref_cell_data.names[i]
    out_data = get_data(out_cell_data[variable_name])
    ref_data = get_data(ref_cell_data[variable_name])
    @test isapprox(out_data, ref_data, atol=atol, rtol=rtol)
  end
end


"""
    compare_point_data(out_filename, ref_filename; atol=500*eps(), rtol=sqrt(eps()))

Test values from the VTK file header and actual (possibly interpolated) point data. Uses
`out_filename` created during testing and compares against `ref_filename` that comes
from the
[`Trixi2Vtk_reference_files` repository](https://github.com/trixi-framework/Trixi2Vtk_reference_files).
"""
function compare_point_data(out_filename, ref_filename; atol=500*eps(), rtol=sqrt(eps()))
  # Load the data from both files
  ref_vtk = VTKFile(ref_filename)
  vtk = VTKFile(out_filename)

  # Compare header information
  @test vtk.byte_order == ref_vtk.byte_order
  @test vtk.compressor == ref_vtk.compressor
  @test vtk.file_type == ref_vtk.file_type
  @test vtk.version == ref_vtk.version

  # check that the number of cells and points match
  @test vtk.n_cells == ref_vtk.n_cells
  @test vtk.n_points == ref_vtk.n_points

  # Compare data information

  # extract the data sets
  out_point_data = get_point_data(vtk)
  ref_point_data = get_point_data(ref_vtk)

  # check that the number of variables and their names match
  @test length(out_point_data.names) == length(ref_point_data.names)
  @test out_point_data.names == ref_point_data.names

  # Note!!
  # Occasionally, for the last equation variable there is an issue
  # that the size of the data extracted with
  # [`ReadVTK.jl`](https://github.com/trixi-framework/ReadVTK.jl)
  # is one byte larger than expected. Somehow this is related to
  # the zlib format and/or how
  # [`WriteVTK.jl`](https://github.com/jipolanco/WriteVTK.jl) created
  # the file in the first place. Even though there is this access error,
  # the `vtu` file is valid and can be used with ParaView or VisIt without issue.
  # Therefore, we check all the variable data except for the last one.

  eqn_check_number = length(ref_point_data.names) == 1 ? length(ref_point_data.names) : length(ref_point_data.names)-1

  # check that the actual plot data is (approximately) the same
  for i in 1:eqn_check_number
    variable_name = ref_point_data.names[i]
    out_data = get_data(out_point_data[variable_name])
    ref_data = get_data(ref_point_data[variable_name])
    @test isapprox(out_data, ref_data, atol=atol, rtol=rtol)
  end
end


"""
    compare_points_and_cells(out_filename, ref_filename; atol=500*eps(), rtol=sqrt(eps()))

Test that the point coordinates and the cell connectivity in `out_filename` match those in
`ref_filename`. This is important for high-order (Lagrange) VTK cells, where a wrong node
ordering results in an invalid VTK file that still has the correct number of points and cells.
"""
function compare_points_and_cells(out_filename, ref_filename; atol=500*eps(), rtol=sqrt(eps()))
  ref_vtk = VTKFile(ref_filename)
  vtk = VTKFile(out_filename)

  @test isapprox(get_points(vtk), get_points(ref_vtk), atol=atol, rtol=rtol)

  cells = get_cells(vtk)
  ref_cells = get_cells(ref_vtk)
  @test cells.connectivity == ref_cells.connectivity
  @test cells.offsets == ref_cells.offsets
  @test cells.types == ref_cells.types

  # Independent of the reference file, check that all 2D Lagrange cells are oriented
  # counterclockwise, i.e., that the nodes are assigned consistently to the VTK cells
  test_counterclockwise_lagrange_cells(vtk)
end


"""
    test_counterclockwise_lagrange_cells(vtk::VTKFile)

Test that the corner nodes of all 2D Lagrange cells (triangles and quadrilaterals) in `vtk`
are ordered counterclockwise, as required by VTK. A wrong assignment of the nodes to the
VTK cells (e.g., a transposed node ordering) results in cells with inverted orientation.
"""
function test_counterclockwise_lagrange_cells(vtk::VTKFile)
  points = get_points(vtk)
  cells = get_cells(vtk)
  # VTK cell type IDs: 69 = VTK_LAGRANGE_TRIANGLE, 70 = VTK_LAGRANGE_QUADRILATERAL
  n_corners = Dict(69 => 3, 70 => 4)

  start = 1
  min_signed_area = Inf
  for (cell_type, offset) in zip(cells.types, cells.offsets)
    if haskey(n_corners, cell_type)
      n = n_corners[cell_type]
      corners = cells.connectivity[start:(start + n - 1)]
      x = points[1, corners]
      y = points[2, corners]
      # Shoelace formula for the signed area of the corner polygon
      signed_area = sum(x[i] * y[mod1(i + 1, n)] - x[mod1(i + 1, n)] * y[i] for i in 1:n) / 2
      min_signed_area = min(min_signed_area, signed_area)
    end
    start = offset + 1
  end

  @test min_signed_area > 0
end


"""
    @timed_testset "name of the testset" #= code to test #=

Similar to `@testset`, but wraps the execution of the testset using `@time`
and prints the name of the testset after execution.
"""
macro timed_testset(name, expr)
  @assert name isa String
  # Escape the whole expression such that `expr` is evaluated in the scope of the caller,
  # e.g., to have access to local (loop) variables
  esc(quote
    @time @testset $name $expr
    flush(stdout)
    @info("Testset " * $name * " finished.\n")
    flush(stdout)
  end)
end


"""
    test_ascii_output(filename; kwargs...)

Convert the Trixi.jl output file `filename` twice, with the default options and with `ascii=true`.
Check that the ASCII files contain only text and store the same values as the default files.
All `kwargs` are passed to `trixi2vtk`.
"""
function test_ascii_output(filename; kwargs...)
  binary_directory = joinpath(outdir, "binary")
  ascii_directory = joinpath(outdir, "ascii")
  @test_nowarn trixi2vtk(filename; output_directory=binary_directory, kwargs...)
  @test_nowarn trixi2vtk(filename; output_directory=ascii_directory, ascii=true, kwargs...)

  vtk_filenames = readdir(binary_directory)
  @test readdir(ascii_directory) == vtk_filenames

  for vtk_filename in vtk_filenames
    vtk = VTKFile(joinpath(binary_directory, vtk_filename))
    ascii_content = read(joinpath(ascii_directory, vtk_filename), String)
    @test isascii(ascii_content)
    # Every data array must be written as text
    @test count("<DataArray", ascii_content) == count("format=\"ascii\"", ascii_content)

    # Depending on the mesh type and the options, the data are stored as cell data or point data
    data = occursin("<CellData>", ascii_content) ? get_cell_data(vtk) : get_point_data(vtk)
    @test !isempty(data.names)
    for name in data.names
      data_array = match(Regex("<DataArray[^>]* Name=\"$name\"[^>]*>([^<]*)</DataArray>"),
                         ascii_content)
      @test parse.(Float64, split(data_array[1])) == get_data(data[name])
    end
  end

  rm(binary_directory, recursive=true)
  rm(ascii_directory, recursive=true)
end


"""
    test_dgmulti(dimension, cases)

Run the `DGMultiMesh` tests for all `cases` in the given `dimension` (`"2d"` or `"3d"`).
Each case is a tuple
`(elixir in examples/dgmulti_<dimension>, prefix of the reference files,
  whether `reinterpolate=false` is supported, additional keyword arguments for the elixir)`.
Uses the global variables `outdir` and `artifacts_dir` of the including test module.
"""
function test_dgmulti(dimension, cases)
  for (elixir, ref_prefix, supports_no_reinterp, elixir_kwargs) in cases
    @testset "$ref_prefix" begin
      isdir(outdir) && rm(outdir, recursive=true)
      run_trixi(joinpath(examples_dir(), "dgmulti_" * dimension, elixir); maxiters=5,
                elixir_kwargs...)
      solution = "solution_" * LEADING_ZEROS * "000005"

      @timed_testset "mesh data" begin
        test_dgmulti_output(dimension, ref_prefix, "mesh.h5", "mesh_celldata.vtu", "mesh",
                            compare_cell_data)
      end

      @timed_testset "solution celldata" begin
        test_dgmulti_output(dimension, ref_prefix, solution * ".h5", solution * "_celldata.vtu",
                            "celldata", compare_cell_data)
      end

      @timed_testset "reinterpolate with nonuniform data" begin
        # Default options: `reinterpolate=true, data_is_uniform=false`
        test_dgmulti_output(dimension, ref_prefix, solution * ".h5", solution * ".vtu",
                            "reinterp", compare_point_data)
      end

      @timed_testset "do not reinterpolate with nonuniform data" begin
        if supports_no_reinterp
          # Output on the solution nodes
          test_dgmulti_output(dimension, ref_prefix, solution * ".h5", solution * ".vtu",
                              "no_reinterp", compare_point_data; reinterpolate=false)
        else
          # Purposely request a bad configuration and check that an error message gets thrown
          @test_throws ArgumentError trixi2vtk(joinpath(outdir, solution * ".h5"),
                                               output_directory=outdir, reinterpolate=false)
        end
      end
    end
  end
end

# Convert `infile` in `outdir`, save the output file to `artifacts` to facilitate
# debugging of failing tests, and compare it to the reference file
function test_dgmulti_output(dimension, ref_prefix, infile, outfilename, ref_suffix,
                             compare_data; kwargs...)
  @test_nowarn trixi2vtk(joinpath(outdir, infile); output_directory=outdir, kwargs...)
  out_file = joinpath(outdir, outfilename)
  cp(out_file, joinpath(artifacts_dir, "$dimension-dgmulti-$ref_prefix-$ref_suffix-$outfilename"),
     force=true)

  # remote file path is actually a URL so it always has the same path structure
  ref_filename = "$(ref_prefix)_$(ref_suffix)_05.vtu"
  ref_file = get_test_reference_file(ref_filename, "$dimension/dgmulti/" * ref_filename)
  compare_points_and_cells(out_file, ref_file)
  compare_data(out_file, ref_file)
end
