package ru.biosoft.mutationeffect.data.gene;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.zip.GZIPInputStream;

import ru.biosoft.mutationeffect.data.Interval;

public class GTFTranscriptsProvider extends TranscriptsProvider
{
    private File gtfFile;
    public GTFTranscriptsProvider(File gtfFile)
    {
        this.gtfFile = gtfFile;
    }

    @Override
    public List<Transcript> getTranscripts() throws Exception
    {
        Map<String, List<Feature>> exons = new HashMap<>();
        Map<String, List<Feature>> cdsSet = new HashMap<>();
        
        InputStream is = new FileInputStream(gtfFile);
        if(gtfFile.getName().endsWith(".gz"))
        	is = new GZIPInputStream(is);

        try (BufferedReader reader = new BufferedReader( new InputStreamReader(is, StandardCharsets.UTF_8) ))
        {
            String line;
            while( ( line = reader.readLine() ) != null && line.startsWith( "#" ) )
                ;
            Pattern patternTranscriptId = Pattern.compile( "transcript_id\\s+\"(.+)\"" );
            Pattern patternGeneId = Pattern.compile( "gene_id\\s+\"(.+)\"" );
            while( line != null )
            {
                String[] fields = line.split("\t", -1);
                if( fields.length != 9 )
                    throw new Exception( "Invalid line " + line );
                String featureType = fields[2];
                Feature feature = new Feature();
                feature.chr = fields[0];
                feature.location = new Interval( Integer.parseInt( fields[3] ), Integer.parseInt( fields[4] ) ).shift( -1 );
                feature.isOnPositiveStrand = fields[6].equals( "+" );

                String transcriptId = null;
                String[] attributes = fields[8].split(";\\s+");
                for(String attribute: attributes)
                {
                    Matcher matcher = patternTranscriptId.matcher(attribute);
                    if(matcher.find())
                        transcriptId = matcher.group(1);
                    else {
                      matcher = patternGeneId.matcher(attribute);
                      if(matcher.find())
                    	  feature.geneId = matcher.group(1);
                    }
                }
               

                Map<String, List<Feature>> container = null;
                if( featureType.equalsIgnoreCase( "exon" ) )
                    container = exons;
                else if( featureType.equalsIgnoreCase( "cds" ) )
                    container = cdsSet;
                if(container != null)
                {
                	 if(transcriptId == null)
                         throw new Exception("transcript_id not set in the line " + line);
                    List<Feature> features = container.get( transcriptId );
                    if(features == null)
                        container.put( transcriptId, features = new ArrayList<>() );
                    features.add( feature );
                }

                line = reader.readLine();
            }
        }

        List<Transcript> result = new ArrayList<>();
        exons.forEach( (transcriptId, exonList)->{
            List<Interval> exonLocations = exonList.stream().map( f->f.location ).sorted().collect(Collectors.toList());
            Interval firstExon = exonLocations.get( 0 );
            Interval lastExon = exonLocations.get( exonLocations.size() - 1 );
            String chr = exonList.get( 0 ).chr;
            boolean isOnPositiveStrand = exonList.get( 0 ).isOnPositiveStrand;
            String geneId = exonList.get(0).geneId;


            List<Feature> cdsFeatures = cdsSet.get( transcriptId );
            if(isOnlyProteinCoding() && cdsFeatures == null)
                return;
            List<Interval> cdsLocations = Collections.emptyList();
            if(cdsFeatures != null)
                cdsLocations = cdsFeatures.stream().map( f->f.location ).sorted().collect(Collectors.toList());

            Transcript t = new Transcript( transcriptId, geneId, chr, new Interval( firstExon.from, lastExon.to ),
                    isOnPositiveStrand, exonLocations, cdsLocations );
            result.add( t );
        } );
        return result;
    }

    private static class Feature
    {
        String geneId;
		Interval location;
        String chr;
        boolean isOnPositiveStrand;
    }

}
