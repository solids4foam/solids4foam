"""Plot the vortices in the wake of the riser at one written time.

    pvbatch plotRiserVortices.py [--time T] [--sections 0.11 ... 0.88]
                                 [--omega 0.5] [--q 0.1] [--output DIR] [case]

Run with pvbatch, the batch Python of ParaView. It reads the fields of the
case at one written time and writes two figures, after Fig. 7.27 of Jaiman
and Joshi (2021):

- riserVortexSections.png: (a) the riser, deformed and coloured by the size
  of its displacement, and the Z-vorticity on cross-sections of the wake,
  shown only where its size is above --omega;
- riserQCriterion.png: (b) the iso-surfaces of the Q-criterion at --q,
  coloured by the Z-vorticity.

The vorticity and the Q-criterion are found from the fluid velocity with the
Gradient filter of ParaView. --time selects the written time, by default the
last one; --sections gives the heights of the cross-sections, as z/L from the
bottom end of the riser. The case may be reconstructed or decomposed. Lengths
are in riser diameters and time in D/U: the case has D = 1 and U = 1.
"""
import argparse
import glob
import os
import sys

try:
    from paraview import simple as pv
except ImportError:
    print("Skipping the plots: run this script with pvbatch, from ParaView")
    sys.exit(0)

# Colours: text, and the diverging map of the space-time plots of
# plotRiserResponse.py for the vorticity, with a grey middle
INK = [0.098, 0.098, 0.098]
DIVERGING = [(0.055, 0.29, 0.59), (0.42, 0.67, 0.95), (0.937, 0.937, 0.937),
             (0.96, 0.62, 0.42), (0.72, 0.20, 0.08)]
RISER_GREY = [0.55, 0.55, 0.55]


def has_fields(path):
    """True if a time directory, other than 0, holds the fluid velocity"""
    for d in glob.glob(os.path.join(path, "*")):
        name = os.path.basename(d)
        try:
            if float(name) > 0 and os.path.isfile(
                    os.path.join(d, "fluid", "U")):
                return True
        except ValueError:
            pass
    return False


def colour_map(array, limit, colours):
    """The colour map of array: the given colours spread evenly from -limit
    to limit, or with no colours the Viridis map from 0 to limit"""
    lut = pv.GetColorTransferFunction(array)
    if colours:
        rgb = []
        for k, c in enumerate(colours):
            rgb += [-limit + 2*limit*k/(len(colours) - 1)] + list(c)
        lut.RGBPoints = rgb
        lut.ColorSpace = "Lab"
    else:
        lut.ApplyPreset("Viridis (matplotlib)", True)
        lut.RescaleTransferFunction(0.0, limit)
    lut.AutomaticRescaleRangeMode = "Never"
    return lut


def colour_bar(view, lut, title):
    bar = pv.GetScalarBar(lut, view)
    bar.Title = title
    bar.ComponentTitle = ""
    bar.TitleColor = INK
    bar.LabelColor = INK
    bar.TitleFontSize = 18
    bar.LabelFontSize = 16
    bar.TitleBold = 1
    bar.RangeLabelFormat = "%-#.2g"
    bar.Visibility = 1
    return bar


def new_view(size):
    view = pv.CreateView("RenderView")
    view.ViewSize = size
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.Background = [1, 1, 1]
    view.EnableRenderOnInteraction = 0
    return view


def title(view, text):
    label = pv.Text(Text=text)
    shown = pv.Show(label, view)
    shown.Color = INK
    shown.FontSize = 20
    shown.WindowLocation = "Upper Left Corner"
    return label


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("case", nargs="?",
                        default=os.path.dirname(os.path.abspath(__file__)))
    parser.add_argument("--time", type=float, default=None,
                        help="written time to plot (default: the last one)")
    parser.add_argument("--sections", type=float, nargs="+",
                        default=[0.11, 0.264, 0.418, 0.572, 0.726, 0.88],
                        help="heights of the cross-sections as z/L")
    parser.add_argument("--omega", type=float, default=0.5,
                        help="smallest |Z-vorticity| shown on the sections "
                             "(default 0.5)")
    parser.add_argument("--q", type=float, default=0.1,
                        help="value of the Q-criterion iso-surfaces "
                             "(default 0.1)")
    parser.add_argument("--output", default=None,
                        help="directory of the figures (default: the case)")
    args = parser.parse_args()
    case = os.path.abspath(args.case)
    output = os.path.abspath(args.output or case)

    # The reader needs a file in the case directory. Allclean removes it
    foam = os.path.join(case, "case.foam")
    if not os.path.exists(foam):
        open(foam, "w").close()

    decomposed = not has_fields(case)
    if decomposed and not glob.glob(os.path.join(case, "processor0")):
        sys.exit("No written fluid fields in " + case)

    def read(region, cells, points):
        """One region of the case, as a single data set"""
        reader = pv.OpenFOAMReader(FileName=foam)
        if decomposed:
            reader.CaseType = "Decomposed Case"
            reader.UpdatePipelineInformation()
        reader.MeshRegions = [region]
        reader.CellArrays = cells
        reader.PointArrays = points
        reader.Createcelltopointfiltereddata = 1
        return reader, pv.MergeBlocks(Input=reader)

    reader, fluid = read("/fluid/internalMesh", ["U"], [])
    _, riser = read("/solid/patch/riser-solid", [], ["pointD"])

    times = [t for t in reader.TimestepValues if t > 0]
    if not times:
        sys.exit("No written time after 0 in " + case)
    time = times[-1] if args.time is None else \
        min(times, key=lambda t: abs(t - args.time))
    if args.time is not None and abs(time - args.time) > 1e-6:
        print("No time %g: the nearest written time is %g" % (args.time, time))
    print("Time %g" % time)
    pv.GetAnimationScene().AnimationTime = time

    # The riser in its deformed shape, with the size of its displacement
    riser = pv.WarpByVector(Input=riser, Vectors=["POINTS", "pointD"])
    riser = pv.Calculator(Input=riser, ResultArrayName="amplitude",
                          Function="sqrt(pointD_X^2 + pointD_Y^2)")
    riser.UpdatePipeline(time)
    zMin, zMax = riser.GetDataInformation().GetBounds()[4:6]
    length = zMax - zMin
    amplitude = riser.PointData["amplitude"].GetRange()[1]
    print("Riser from z = %g to %g; largest displacement %.3f D"
          % (zMin, zMax, amplitude))

    # Vorticity and Q-criterion of the fluid velocity
    gradient = pv.Gradient(Input=fluid, ScalarArray=["POINTS", "U"],
                           ComputeGradient=0, ComputeVorticity=1,
                           VorticityArrayName="vorticity",
                           ComputeQCriterion=1, QCriterionArrayName="Q")
    gradient = pv.Calculator(Input=gradient, ResultArrayName="omegaZ",
                             Function="vorticity_Z")

    os.makedirs(output, exist_ok=True)

    def save(view, name, size, direction, distance):
        """Look at the riser and its near wake from the given direction and
        distance, in riser lengths, and write the view"""
        middle = [4.0, 0.0, zMin + 0.5*length]
        norm = sum(d*d for d in direction)**0.5
        # The first render of a view resets its camera: render before
        # setting it
        pv.Render(view)
        view.CameraFocalPoint = middle
        view.CameraPosition = \
            [m + distance*length*d/norm for m, d in zip(middle, direction)]
        view.CameraViewUp = [0, 0, 1]
        view.CameraViewAngle = 30
        pv.Render(view)
        pv.SaveScreenshot(os.path.join(output, name), view,
                          ImageResolution=size)

    # (a) Z-vorticity on cross-sections, where it is large
    limit = 1.0
    size = [1300, 1400]
    view = new_view(size)
    sections = []
    for zL in args.sections:
        cut = pv.Slice(Input=gradient, SliceType="Plane",
                       Triangulatetheslice=0)
        cut.SliceType.Origin = [0, 0, zMin + zL*length]
        cut.SliceType.Normal = [0, 0, 1]
        strong = pv.Calculator(Input=cut, ResultArrayName="absOmegaZ",
                               Function="abs(omegaZ)")
        strong = pv.Clip(Input=strong, ClipType="Scalar",
                         Scalars=["POINTS", "absOmegaZ"], Value=args.omega,
                         Invert=0)
        sections.append(strong)
    sections = pv.AppendDatasets(Input=sections)
    shown = pv.Show(sections, view)
    pv.ColorBy(shown, ("POINTS", "omegaZ"))
    vorticity = colour_map("omegaZ", limit, DIVERGING)
    colour_bar(view, vorticity, "Z-vorticity D/U").WindowLocation = \
        "Lower Right Corner"

    shown = pv.Show(riser, view)
    pv.ColorBy(shown, ("POINTS", "amplitude"))
    amplitudes = colour_map("amplitude", max(amplitude, 1e-3), None)
    bar = colour_bar(view, amplitudes, "Displacement / D")
    bar.WindowLocation = "Lower Left Corner"
    title(view, "(a) Z-vorticity on cross-sections where its size is above "
          "%g, t U/D = %g" % (args.omega, time))

    # From the side and well above, so that the sections open up
    save(view, "riserVortexSections.png", size, [-0.2, -1.0, 1.2], 1.8)

    # (b) Iso-surfaces of the Q-criterion
    size = [1100, 1500]
    view = new_view(size)
    surfaces = pv.Contour(Input=gradient, ContourBy=["POINTS", "Q"],
                          Isosurfaces=[args.q], ComputeScalars=0,
                          ComputeNormals=1)
    surfaces = pv.Calculator(Input=surfaces, ResultArrayName="omegaZ",
                             Function="vorticity_Z")
    shown = pv.Show(surfaces, view)
    pv.ColorBy(shown, ("POINTS", "omegaZ"))
    # ColorBy may rescale the map to the data, which near the riser wall is
    # far above the range of the wake: set it again
    vorticity = colour_map("omegaZ", limit, DIVERGING)
    colour_bar(view, vorticity, "Z-vorticity D/U").WindowLocation = \
        "Lower Right Corner"
    shown = pv.Show(riser, view)
    pv.ColorBy(shown, None)
    shown.AmbientColor = RISER_GREY
    shown.DiffuseColor = RISER_GREY
    title(view, "(b) Iso-surfaces of the Q-criterion at Q = %g, "
          "t U/D = %g" % (args.q, time))

    # From the side, normal to the flow and to the riser
    save(view, "riserQCriterion.png", size, [0.05, -1.0, 0.1], 2.2)

    print("Written riserVortexSections.png and riserQCriterion.png in "
          + output)


if __name__ == "__main__":
    main()
