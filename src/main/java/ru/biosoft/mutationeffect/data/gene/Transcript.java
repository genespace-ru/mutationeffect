package ru.biosoft.mutationeffect.data.gene;

import java.util.Collections;
import java.util.List;

import ru.biosoft.mutationeffect.data.Interval;

/**
 * All locations are zero based 
 */
public class Transcript
{
    private String name;
    private String geneId;
    String chromosome;
    private Interval location;
    private boolean isOnPositiveStrand;
    private List<Interval> exonLocations;
    private List<Interval> cdsLocations;
    private int length;
    
    public Transcript(String name, String geneId, String chromosome, Interval location, boolean isOnPositiveStrand,
            List<Interval> exonLocations, List<Interval> cdsLocations)
    {
        this.name = name;
        this.geneId = geneId;
        this.chromosome = chromosome;
        this.location = location;
        this.isOnPositiveStrand = isOnPositiveStrand;
        this.exonLocations = exonLocations;
        this.cdsLocations = cdsLocations != null?
                cdsLocations : Collections.<Interval>emptyList();
        for(Interval exon : exonLocations)
            length += exon.getLength();
    }

    public String getName()
    {
        return name;
    }
    
    public String getGeneId()
    {
    	return geneId;
    }
    
    public String getChromosome()
    {
        return chromosome;
    }
    
    /**
     * @return genomic interval occupied by transcript
     */
    public Interval getLocation()
    {
        return location;
    }
    
    public int getLength()
    {
        return length;
    }
    
    public boolean isOnPositiveStrand()
    {
        return isOnPositiveStrand;
    }

    /**
     * @return genomic intervals of exons in ascending  coordinate order
     * */
    public List<Interval> getExonLocations()
    {
        return exonLocations;
    }
    
    /**CDS does't include stop codon!
     * 
     * @return intervals of coding part on genome
     */
    public List<Interval> getCDSLocations()
    {
        return cdsLocations;
    }
    
    public boolean isCoding()
    {
        return !cdsLocations.isEmpty();
    }

	public int getCodingLength() {
		int res=0;
		for(Interval i : cdsLocations)
			res += i.getLength();
		return res;
	}

	public DiscontinuousCoordinateSystem getCDNACoordSystem()
	{
		return new DiscontinuousCoordinateSystem(exonLocations, !isOnPositiveStrand);
	}
	
	public DiscontinuousCoordinateSystem getCodingCoordSystem()
	{
		return new DiscontinuousCoordinateSystem(cdsLocations, !isOnPositiveStrand);
	}
/*    
    public Sequence getSequence(Sequence chrSequence) throws Exception
    {
        List<Interval> exonLocationsOnChr = new ArrayList<>();
        for( Interval i : getExonLocations() )
            exonLocationsOnChr.add( i.shift( chrSequence.getStart() ) );
        DiscontinuousCoordinateSystem coordSystem = new DiscontinuousCoordinateSystem( exonLocationsOnChr, !isOnPositiveStrand() );
        Sequence processedSequence = new DiscontinuousSequence( getName(), chrSequence, coordSystem );
        return processedSequence;
    }
    */

}
