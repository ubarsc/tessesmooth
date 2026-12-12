#!/usr/bin/env python
"""
A proof-of-concept for a polygon smoothing algorithm

"""
import sys
import os
import argparse
import copy
import ast

from osgeo import ogr
import shapely.wkb
import shapely.plotting
from matplotlib import pyplot       # noqa
from shapelysmooth import taubin_smooth


ogr.UseExceptions()


__version__ = "0.9.0"


def getCmdargs():
    """
    Get command line arguments
    """
    p = argparse.ArgumentParser(description="""
        Re-create the given polygon vector file, but with the polygons smoothed. Uses
        the 'taubin_smooth' function from the 'shapelysmooth' package to do the smoothing.
        """)
    p.add_argument("--infile", help="Input polygon vector file to be smoothed")
    p.add_argument("--outfile", help=("Output smoothed polygon vector file. " +
        "Currently must be a GPKG file (extension '.gpkg')"))
    p.add_argument("--numiter", type=int, default=2,
        help="Number of smoothing iterations (default=%(default)s)")
    p.add_argument("--strength", type=float, default=0.4,
        help="Strength of smoothing at each iteration (0 < strength < 1) (default=%(default)s)")
    p.add_argument("--omitattributes", default=False, action="store_true",
        help=("Omit attributes from output. Default will copy all attributes " +
            "from infile to outfile"))
    p.add_argument("--nosmooth", default=False, action="store_true",
        help="For testing only. Decompose and re-build polygons, but without smoothing")
    p.add_argument("--version", default=False, action="store_true",
        help="Print version number")
    cmdargs = p.parse_args()

    if cmdargs.version:
        print(__version__)
        sys.exit()

    if cmdargs.infile is None:
        print("--infile is required")
        sys.exit()
    if cmdargs.outfile is None:
        print("--outfile is required")
        sys.exit()

    return cmdargs


def main():
    """
    Main routine
    """
    cmdargs = getCmdargs()

    outfile = cmdargs.outfile
    inDS = ogr.Open(cmdargs.infile)
    inLyr = inDS.GetLayer()
    checkSpatialIndex(inLyr, cmdargs.infile)
    srs = inLyr.GetSpatialRef()
    drvr = ogr.GetDriverByName('GPKG')
    if os.path.exists(outfile):
        drvr.DeleteDataSource(outfile)
    outDS = drvr.CreateDataSource(outfile)
    outLyr = outDS.CreateLayer(inLyr.GetName(), srs=srs, geom_type=inLyr.GetGeomType())
    if not cmdargs.omitattributes:
        createAttributes(inLyr, outLyr)

    stdSmoothParams = SmoothingParams(cmdargs.strength, cmdargs.numiter, nosmooth=cmdargs.nosmooth)
    featDefn = outLyr.GetLayerDefn()
    failedPolygons = {}
    fidList = getFIDlist(inLyr)

    for fid in fidList:
        inFeat = inLyr.GetFeature(fid)
        geom = inFeat.GetGeometryRef()
        if geom.GetDimension() > 2:
            raise ValueError(f"Geometry dimension {geom.GetDimension()} > 2")
        polygonList = separateMultiGeometry(geom)

        smoothedPolyList = []
        for singlePoly in polygonList:
            (segmentList, nbrFids) = decomposePolygon(singlePoly, inLyr, inFeat)

            # At this point, smooth each of the individual segment geometries
            smoothedSegmentList = []
            for segment in segmentList:
                smoothedSegment = smoothSeg(segment, stdSmoothParams)
                smoothedSegmentList.append(smoothedSegment)

            # Do a check for crossed segment pairs, which would prevent creation of
            # smoothed polygon
            if not stdSmoothParams.nosmooth:
                crossedPairsList = findCrossedPairs(smoothedSegmentList)
            else:
                crossedPairsList = []
            if len(crossedPairsList) == 0:
                outPoly = reconstructPolygon(smoothedSegmentList)
            else:
                # Just make an empty one. We will re-do later
                outPoly = ogr.Geometry(ogr.wkbPolygon)
                failedPolygons[fid] = (segmentList, smoothedSegmentList, crossedPairsList, nbrFids)

            smoothedPolyList.append(outPoly)

        # If we started with MultiPolygon, the smoothed version should also be one,
        # otherwise it is a single Polygon
        if len(smoothedPolyList) == 1:
            outGeom = smoothedPolyList[0]
        else:
            outGeom = makeMultiPolygon(smoothedPolyList)

        outFeat = ogr.Feature(featDefn)
        outFeat.SetFID(fid)
        if not cmdargs.omitattributes:
            copyAttributes(inFeat, outFeat)
        outFeat.SetGeometry(outGeom)
        outLyr.CreateFeature(outFeat)

    checkNeighbourFailures(failedPolygons)

    for fid in failedPolygons:
        (segmentList, smoothedSegmentList, crossedPairsList, neighbourFids) = failedPolygons[fid]
        redoFailedPolygon(inLyr, outLyr, fid, segmentList, smoothedSegmentList, stdSmoothParams,
            crossedPairsList, neighbourFids)


def getFIDlist(lyr):
    """
    Get list of all feature ID values (FIDs) for the given layer
    """
    fidList = [lyr.GetNextFeature().GetFID() for i in range(lyr.GetFeatureCount())]
    return fidList


def reconstructPolygon(smoothedSegmentList):
    """
    Reconstruct the polygon from the smoothed segments
    """
    multiGeom = ogr.Geometry(ogr.wkbGeometryCollection)
    for segment in smoothedSegmentList:
        segmentLineString = ogr.ForceToLineString(segment)
        if segmentLineString.GetGeometryType() == ogr.wkbMultiLineString:
            linestringList = separateMultiGeometry(segmentLineString)
            for linestringGeom in linestringList:
                multiGeom.AddGeometry(linestringGeom)
        else:
            multiGeom.AddGeometry(segmentLineString)

    polygonGeom = multiGeom.BuildArea()

    if polygonGeom is None:
        # Just make an empty one for now.
        polygonGeom = ogr.Geometry(ogr.wkbPolygon)
    polygonGeom = ogr.ForceToPolygon(polygonGeom)
    return polygonGeom


def decomposePolygon(singlePoly, inLyr, feat1):
    """
    Break down the given polygon Geometry into individual segments. Each segment is a single
    linestring of the join between the given polygon and one of its neighbours. The ends of
    each segment are vertices where 3 (or more) polygons meet.

    This works by setting the given polygon as a spatial filter, and loading everything
    which matches. This restricts to only those features which intersect with it. Then
    for each neighbouring feature, the intersection with the main polygon gives the
    boundary linestring between them.

    There are a number of tricky details involved, but that is the main idea.
    """
    inLyr.SetSpatialFilter(singlePoly)
    intersectionList = []
    neighbourFids = set()
    nonSharedGeom = getOuterRing(singlePoly)
    for feat2 in inLyr:
        if not feat1.Equal(feat2):
            # The Geometry of a neighbouring feature
            nbrGeom = feat2.GetGeometryRef()
            nbrFID = feat2.GetFID()
            intersectionGeom = singlePoly.Intersection(nbrGeom)
            if not intersectionGeom.IsEmpty():
                intersectionGeom = repeatedForceToLineString(intersectionGeom)
                if (intersectionGeom.GetGeometryType() in
                        (ogr.wkbMultiLineString, ogr.wkbGeometryCollection)):
                    linestringList = separateMultiGeometry(intersectionGeom)
                    # Discard point intersections
                    linestringList = [g for g in linestringList
                        if g.GetGeometryType() != ogr.wkbPoint]
                    intersectionList.extend(linestringList)
                    if len(linestringList)> 0:
                        neighbourFids.add(nbrFID)
                elif intersectionGeom.GetGeometryType() != ogr.wkbPoint:
                    intersectionList.append(intersectionGeom)
                    neighbourFids.add(nbrFID)
                nonSharedGeom = nonSharedGeom.Difference(intersectionGeom)

    inLyr.SetSpatialFilter(None)

    segmentList = copy.copy(intersectionList)
    if not nonSharedGeom.IsEmpty():
        if nonSharedGeom.GetGeometryType() == ogr.wkbMultiLineString:
            linestringList = separateMultiGeometry(nonSharedGeom)
            segmentList.extend(linestringList)
        elif nonSharedGeom.GetGeometryType() != ogr.wkbPoint:
            segmentList.append(nonSharedGeom)

    return (segmentList, neighbourFids)


def makeMultiPolygon(polyList):
    """
    Make a MultiPolygon from a list of single polygons
    """
    outGeom = ogr.Geometry(ogr.wkbMultiPolygon)
    for poly in polyList:
        outGeom.AddGeometry(poly)
    return outGeom


multiPartGeoms = set([ogr.wkbGeometryCollection, ogr.wkbMultiPoint, ogr.wkbMultiLineString,
    ogr.wkbMultiPolygon])


def separateMultiGeometry(geom):
    """
    Separates a multi-part geometry into a list of individual geometries. Always returns
    a list of individual Polygon Geometries. If input geom is already a single
    Polygon, return just a list containing only that geom.
    """
    isMultiPart = (geom.GetGeometryType() in multiPartGeoms)
    if isMultiPart:
        geomDict = ast.literal_eval(geom.ExportToJson())
        geomType = geomDict['type']
        if geomType.startswith("Multi"):
            outGeomType = geomType[len("Multi"):]
            singleList = []
            multiCoordsList = geomDict['coordinates']
            for singleCoords in multiCoordsList:
                singleDict = {"type": outGeomType}
                singleDict['coordinates'] = singleCoords
                singleGeom = ogr.CreateGeometryFromJson(str(singleDict))
                singleList.append(singleGeom)
        elif geomType == "GeometryCollection":
            singleList = []
            for singleJson in geomDict["geometries"]:
                # Recursive call to separate any sub-geometry
                subGeom = ogr.CreateGeometryFromJson(str(singleJson))
                subGeomList = separateMultiGeometry(subGeom)
                singleList.extend(subGeomList)
    else:
        singleList = [geom]

    return singleList


def repeatedForceToLineString(geom):
    """
    Runs ogr.ForceToLineString(), but repeats it until it no longer
    changes the geometry.
    """
    prevGeomCount = -1
    while geom.GetGeometryCount() != prevGeomCount:
        prevGeomCount = geom.GetGeometryCount()
        geom = ogr.ForceToLineString(geom)
    return geom


def smoothSeg(segment, smoothParams):
    """
    Smooth a single segment
    """
    if smoothParams.nosmooth:
        smoothedSegment = segment.Clone()
    else:
        shapelyGeom = shapely.wkb.loads(bytes(segment.ExportToIsoWkb()))
        smoothedShapelyGeom = smoothingFunc(shapelyGeom, smoothParams)

        if isinstance(smoothedShapelyGeom, shapely.Geometry):
            smoothedSegment = ogr.CreateGeometryFromWkb(shapely.wkb.dumps(smoothedShapelyGeom))
        else:
            print('smoothedShapelyGeom is', smoothedShapelyGeom)
            print('unsmoothed is', segment)
            # Use the unsmoothed one for now. Sigh....
            smoothedSegment = copy.copy(segment)
    return smoothedSegment


def smoothingFunc(geom, smoothParams):
    """
    Apply the smoothing function to the given geometry (which has been converted to
    shapely.Geometry rather than ogr.Geometry). Copes with things like MultiPolygons,
    by recursively smoothing the individual polygons.

    """
    if smoothParams.nosmooth:
        smoothedShapelyGeom = geom
    elif hasattr(geom, 'geoms'):
        smoothedGeomList = [smoothingFunc(g, smoothParams) for g in geom.geoms]
        if len(smoothedGeomList) == 1:
            smoothedShapelyGeom = smoothedGeomList[0]
        elif geom.geom_type == "MultiPolygon":
            smoothedShapelyGeom = shapely.MultiPolygon(smoothedGeomList)
        elif geom.geom_type == "MultiLineString":
            smoothedShapelyGeom = shapely.MultiLineString(smoothedGeomList)
        elif geom.geom_type == "GeometryCollection":
            smoothedShapelyGeom = shapely.GeometryCollection(smoothedGeomList)
        elif geom.geom_type == "MultiPoint":
            smoothedShapelyGeom = shapely.MultiPoint(smoothedGeomList)
        else:
            raise ValueError(f"Unknown collection type '{geom.geom_type}'")
    elif geom.geom_type == "Point":
        smoothedShapelyGeom = geom
    else:
        # Use Taubin smoothing, with the given parameters
        smoothedShapelyGeom = taubin_smooth(geom, steps=smoothParams.numiter,
            factor=smoothParams.strength, mu=-smoothParams.strength)
        while not smoothedShapelyGeom.is_simple:
            smoothParams = smoothParams.reduceSmoothing()
            smoothedShapelyGeom = taubin_smooth(geom, steps=smoothParams.numiter,
                factor=smoothParams.strength, mu=-smoothParams.strength)

    return smoothedShapelyGeom


def plotGeom(geom):
    """
    Purely for testing purposes. Does a simple plot of the given geometry, using matplotlib
    graphics (i.e. requires pyplot.show() or equivalent to be called afterwards).
    """
    shapelyGeom = shapely.wkb.loads(bytes(geom.ExportToIsoWkb()))
    geom_type = shapelyGeom.geom_type
    if geom_type == "Polygon":
        shapely.plotting.plot_polygon(shapelyGeom)
    elif geom_type == "LineString":
        shapely.plotting.plot_line(shapelyGeom)


def getOuterRing(geom):
    """
    Return a LINESTRING geom of the outer ring of the given polygon/multipolygon geometry
    """
    geomDict = ast.literal_eval(geom.ExportToJson())
    geomType = geomDict['type']
    if geomType not in ['Polygon', 'MultiPolygon']:
        raise ValueError(f"Geom type is '{geomType}', only handle polygon/multipolygon")

    multiPolyCoords = geomDict['coordinates']
    if geomType == "Polygon":
        multiPolyCoords = [multiPolyCoords]

    multiOuterCoords = [polyCoords[0] for polyCoords in multiPolyCoords]

    if len(multiOuterCoords) == 1:
        newGeomDict = {"type": "LineString", "coordinates": multiOuterCoords[0]}
    else:
        newGeomDict = {"type": "MultiLineString", "coordinates": multiOuterCoords}

    newGeom = ogr.CreateGeometryFromJson(str(newGeomDict))
    return newGeom


def findCrossedPairs(segmentList):
    """
    Finds all the pairs of segments which cross each other. Uses the GEOS Crosses
    function to test.

    Note that this finds a pair as 'crossing' even if they actually only touch
    at a single point. This is not intended, and is the reason why we can't reliably use
    this on the unsmoothed segments. It finds crossing pairs when they only touch at a
    single corner, which happens quite routinely in the original unsmoothed 'staircase'
    segments. It is very much less likely with the smoothed data, so is considered safe
    to use for that.
    """
    numSeg = len(segmentList)
    crossedPairsList = []
    for i in range(numSeg):
        for j in range(i + 1, numSeg):
            if segmentList[i].Crosses(segmentList[j]):
                crossedPairsList.append((i, j))
    return crossedPairsList


def redoFailedPolygon(inLyr, outLyr, fid, segmentList, smoothedSegmentList, smoothParams,
        crossedPairsList, neighbourFids):
    """
    Re-do a single failed polygon.

    A polygon can fail when two of its segments are sufficiently changed by the
    smoothing that they end up crossing over each other. When the segments are re-built
    into a whole polygon, the crossover results in a self-crossing polygon, which is
    not allowed, and so the re-build fails.

    In order to fix this, we re-smooth the offending pair of segments with the strength
    parameter sufficiently reduced that the segments no longer cross over each other.
    However, this requires that the neighbouring polygons which share those two segments
    must also be re-smoothed, using the same reduced smoothing strength. The latter step
    is performed in the redoAllNeighourSegments() function, called at the end of this one.
    """
    # Find a new, reduced strength parameter which prevents all of the crossings
    # in this polygon
    for (i, j) in crossedPairsList:
        reducedSmoothParams = findReducedSmoothing(segmentList, smoothedSegmentList,
            i, j, smoothParams)

    # Now reconstruct the polygon with all previously-crossing segments smoothed only
    # with the reduced smoothing params
    for (i, j) in crossedPairsList:
        segGeom_i = shapely.wkb.loads(bytes(segmentList[i].ExportToIsoWkb()))
        segGeom_j = shapely.wkb.loads(bytes(segmentList[j].ExportToIsoWkb()))
        smthSeg_i = smoothingFunc(segGeom_i, reducedSmoothParams)
        smthSeg_j = smoothingFunc(segGeom_j, reducedSmoothParams)
        smoothedSegmentList[i] = ogr.CreateGeometryFromWkb(shapely.wkb.dumps(smthSeg_i))
        smoothedSegmentList[j] = ogr.CreateGeometryFromWkb(shapely.wkb.dumps(smthSeg_j))

    # Re-create this polygon with new less smooth segments
    newGeom = reconstructPolygon(smoothedSegmentList)
    # Re-write it to the output file
    feat = outLyr.GetFeature(fid)
    feat.SetGeometry(newGeom)
    outLyr.UpsertFeature(feat)

    redoAllNeighourSegments(inLyr, outLyr, fid, segmentList, crossedPairsList, neighbourFids,
        smoothParams, reducedSmoothParams)


def redoAllNeighourSegments(inLyr, outLyr, fid, primarySegList, crossedPairsList, neighbourFids,
        stdSmoothParams, reducedSmoothParams):
    """

    """
    # Now re-do the corresponding segments in the neighbouring polygons
    for nbrFid in neighbourFids:
        nbrFeat = inLyr.GetFeature(nbrFid)
        nbrGeom = nbrFeat.GetGeometryRef()
        nbrPolygonList = separateMultiGeometry(nbrGeom)

        nbrSmoothedPolyList = []
        nbrNeedsResmooth = False
        for singlePoly in nbrPolygonList:
            (nbrSegmentList, _) = decomposePolygon(singlePoly, inLyr, nbrFeat)

            # Find the segment(s) which match the ones for our current geometry
            numSeg = len(nbrSegmentList)
            numCrossedSeg = len(crossedPairsList)
            segNdxsToReplace = []
            for i in range(numSeg):
                for j in range(numCrossedSeg):
                    crossedPair = crossedPairsList[j]
                    for jj in crossedPair:
                        if lineSegmentsEqual(nbrSegmentList[i], primarySegList[jj]):
                            segNdxsToReplace.append((i, jj))

            if len(segNdxsToReplace) > 0:
                nbrNeedsResmooth = True

                # Smooth all the segments with original smoothing
                smoothedNbrSegmentList = []
                for i in range(numSeg):
                    for (ii, _) in segNdxsToReplace:
                        nbrSegment = nbrSegmentList[i]
                        if i == ii:
                            p = reducedSmoothParams
                        else:
                            p = stdSmoothParams
                        smoothedNbrSegment = smoothSeg(nbrSegment, p)
                        smoothedNbrSegmentList.append(smoothedNbrSegment)

                nbrSmoothedPoly = reconstructPolygon(smoothedNbrSegmentList)
                nbrSmoothedPolyList.append(nbrSmoothedPoly)
            else:
                nbrSmoothedPolyList.append(singlePoly)

        if nbrNeedsResmooth:
            if len(nbrSmoothedPolyList) == 1:
                outGeom = nbrSmoothedPolyList[0]
            else:
                outGeom = makeMultiPolygon(nbrSmoothedPolyList)

            outFeat = outLyr.GetFeature(nbrFid)
            outFeat.SetGeometry(outGeom)
            outLyr.UpsertFeature(outFeat)


def findReducedSmoothing(segmentList, smoothedSegmentList, i, j, smoothParams):
    """
    Redo the polygon with less aggressive smoothing (of just the 2 crossing segments) until
    the crossing segments no longer cross
    """
    smthSeg_i = shapely.wkb.loads(bytes(smoothedSegmentList[i].ExportToIsoWkb()))
    smthSeg_j = shapely.wkb.loads(bytes(smoothedSegmentList[j].ExportToIsoWkb()))
    segGeom_i = shapely.wkb.loads(bytes(segmentList[i].ExportToIsoWkb()))
    segGeom_j = shapely.wkb.loads(bytes(segmentList[j].ExportToIsoWkb()))
    while smthSeg_i.crosses(smthSeg_j):
        smoothParams = smoothParams.reduceSmoothing()
        smthSeg_i = smoothingFunc(segGeom_i, smoothParams)
        smthSeg_j = smoothingFunc(segGeom_j, smoothParams)

    # Return the new smoothing parameters
    return smoothParams


def checkNeighbourFailures(failedPolygons):
    """
    Check for neighbouring polygons which both failed. We don't really cope with this, so
    skip them both
    """
    fidsToSkip = set()

    for fid in failedPolygons:
        neighbourFids = failedPolygons[fid][-1]
        for nbrFID in neighbourFids:
            if nbrFID in failedPolygons:
                fidsToSkip.add(fid)
                fidsToSkip.add(nbrFID)
                print(f"WARNING: The smoothed geometries for features {fid} and {nbrFID} " +
                    "are immediate neighbours, and both contain crossing line-segments. " +
                    "We cannot currently repair them both, so both are omitted from output")

    # Remove the skip FIDs from failedPolygons, as they will stay failed.
    for fid in fidsToSkip:
        failedPolygons.pop(fid)


def lineSegmentsEqual(seg1, seg2):
    """
    Tests if the two given line segments are equal. This means that they represent the same
    segment, even if there are differences in things like point order. This requirement is
    why we cannot use Geometry.Equal(), which is False when the points are in reverse order.
    """
    points1 = lineSegToPointSet(seg1)
    points2 = lineSegToPointSet(seg2)
    return (points1 == points2)


def lineSegToPointSet(seg):
    """
    Convert a line segment into a set() of the vertices which comprise it.
    """
    geomType = seg.GetGeometryType()
    if geomType != ogr.wkbLineString:
        raise ValueError(f"Line seg geom type is {geomType} instead of {ogr.wkbLineString}")

    pointList = seg.GetPoints()
    pointSet = set(pointList)
    return pointSet


class SmoothingParams:
    """
    Hold the parameters which control the amount of smoothing
    """
    def __init__(self, strength, numiter, nosmooth=False):
        self.nosmooth = nosmooth
        self.strength = strength
        self.numiter = numiter

        # If we think we are smoothing, but with zero for either strength or numiter, then we are
        # actually not smoothing. However, the predicate for finding crossed line segments is
        # unreliable on genuinely unsmoothed data (see findCrossedPairs() for details), so
        # to avoid ever using it, we make it clear that we are not actually smoothing.
        if (strength == 0) or (numiter == 0):
            self.nosmooth = True

    def reduceSmoothing(self):
        "Return a copy with reduced smoothing"
        paramStep = 0.1
        strength = max(0, self.strength - paramStep)
        newParams = SmoothingParams(strength, self.numiter, nosmooth=self.nosmooth)
        return newParams


def createAttributes(inLyr, outLyr):
    """
    Create matching vector attribute columns in output layer
    """
    inLyrDef = inLyr.GetLayerDefn()
    numFields = inLyrDef.GetFieldCount()
    for i in range(numFields):
        fieldDef = inLyrDef.GetFieldDefn(i)
        outLyr.CreateField(fieldDef)


def copyAttributes(inFeat, outFeat):
    """
    Copy all attributes from input feature to output
    """
    numFields = inFeat.GetFieldCount()
    for i in range(numFields):
        val = inFeat.GetField(i)
        outFeat.SetField(i, val)


def checkSpatialIndex(lyr, filename):
    """
    Check whether the given layer has Spatial Index capability
    """
    if not lyr.TestCapability(ogr.OLCFastSpatialFilter):
        print(f"\nWARNING: No fast spatial filter available for infile {filename}.",
            "Performance may suffer\n")


if __name__ == "__main__":
    main()
