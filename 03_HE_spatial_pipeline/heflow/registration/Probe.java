import java.io.*;
import java.nio.file.*;
import java.util.Locale;
import loci.common.DebugTools;
import loci.formats.MetadataTools;
import loci.formats.in.CellSensReader;
import loci.formats.meta.IMetadata;
import ome.units.UNITS;

public class Probe {
    public static void main(String[] args) throws Exception {
        DebugTools.setRootLevel("ERROR");
        Locale.setDefault(Locale.ROOT);
        try (PrintWriter w = new PrintWriter(Files.newBufferedWriter(Path.of(args[2]), StandardOpenOption.CREATE_NEW))) {
            w.println("scan,n_series,n_levels,w,h,um_x,um_y,scale_level,level_w,level_h,interleaved,r,g,b");
            String code=args[0];
            System.out.println("Reading " + code);
            try (CellSensReader r = new CellSensReader()) {
                r.setFlattenedResolutions(false);
                IMetadata m=MetadataTools.createOMEXMLMetadata();
                r.setMetadataStore(m);
                r.setId(args[1]);
                int nx=r.getSizeX(),ny=r.getSizeY();
                double ux=m.getPixelsPhysicalSizeX(0).value(UNITS.MICROMETER).doubleValue();
                double uy=m.getPixelsPhysicalSizeY(0).value(UNITS.MICROMETER).doubleValue();
                int level=Math.min(3, r.getResolutionCount()-1);
                r.setResolution(level);
                int x=r.getSizeX()/2, y=r.getSizeY()/2;
                byte[] v=r.openBytes(0,x,y,1,1);
                w.printf("%s,%d,%d,%d,%d,%.10f,%.10f,%d,%d,%d,%s,%d,%d,%d%n",code,r.getSeriesCount(),r.getResolutionCount(),nx,ny,ux,uy,level,r.getSizeX(),r.getSizeY(),r.isInterleaved(),v[0]&255,v[1]&255,v[2]&255);
                w.flush();
            }
        }
    }
}
