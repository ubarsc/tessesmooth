# Tessesmooth
Tessesmooth is a program for smoothing polygon files such that the boundaries between
adjacent polygons will be smoothed in the same way. This means that if there are no
gaps or overlaps in the input, there will be none in the output.

It is aimed at the polygon vectors produced by image segmentation. Such polygons are typically
contiguous (i.e. no gaps or overlaps), but if created directly from the segmented imagery,
they also typically include all the corners and staircase effects of the individual pixels.
In some contexts this is undesirable, and so one may wish to smooth the polygons. However, if
each polygon is smoothed independently, this introduces many gaps and overlaps between polygons.
This program smoothes the boundaries between polygons, and reconstructs the polygons from those
smoothed line segments.

The result is, of course, an approximation of the input. If one requires strict fidelity to the original data, one should not be smoothing it.

## The Name
In mathematics, a tesselation (in 2 dimensions) is a covering of the plane with arbitrary planar shapes that contains no gaps or overlaps (see [Tesselation](https://en.wikipedia.org/wiki/Tessellation)).
The name `tessesmooth` is a [portmanteau word](https://en.wikipedia.org/wiki/Portmanteau), describing what the program does.

## File Formats
The input and output vector files are read/written using GDAL/OGR. Reading the input files makes
heavy use of spatial indexing, in order to efficiently find neighbouring polygons, so performance
on large files may suffer if the input file does not include a spatial index. The GeoPackage format
(GPKG) is highly recommended. If no spatial index is found, a warning is printed to stdout.

Currently the program only writes GPKG outputs, but I might make this selectable if there is interest.

## Usage

The program is command-line only. It takes `-h` or `--help`, which will explain how it should be run. Usually it will be something simple like
```bash
tessesmooth --infile segments.gpkg --outfile smoothsegments.gpkg
```

## Dependencies
This program is written in Python, and requires the following packages to be installed

  * GDAL/OGR, including its Python bindings. It is recommended that this be installed using a
    package manager such as `conda`, or similar.
  * shapelysmooth. This requires binary libraries, including for the shapely package, so it
    is recommended that it be installed using the same package manager as used for GDAL/OGR
    (e.g. use `conda` to install from the `conda-forge` channel) to ensure binary compatibility.

It is strongly recommended that these be installed in a specific environment (e.g. venv, conda env)
before attempting to install tessesmooth.

## Download/Installation
The software can be installed directly from the repository, with something like the following (substituting the lastest version number)

```bash
pip install https://github.com/ubarsc/tessesmooth/releases/download/1.0.0/tessesmooth-1.0.0.tar.gz
```

## Limitations
There are a small number of topological oddities which the program does not currently cope with.

There are routinely some polygons for which the initial smoothing will fail, due to induced self-crossing events. Most of these will be dealt with automatically, resulting in slightly weaker smoothing for the relevent line segments. However, the following two situations are not automatically repaired. I do not know if these situations will ever arise, but if they do, the code will not deal with them as well as one might hope.

 1. **Adjacent Polygon Failures**. If two adjacent polygons both create self-crossings between pairs of segments, the repair mechanisms will not cope with finding reduced smoothing parameters for both polygons at once (to make the shared segments match). This event is checked for, and the affected polygons will be left empty, and a warning message printed to stdout.
 2. **Separated Polygon Failures**. If two non-adjacent polygons have self-crossing failures, and are both neighbours of a single successful polygon, then the re-smoothed versions will not necessarily match at their boundaries, and there could be some small gaps and/or overlaps introduced. The program would not detect this condition, and would write the output wth the gaps/overlaps included.
