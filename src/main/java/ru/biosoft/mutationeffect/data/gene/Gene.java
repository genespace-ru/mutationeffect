package ru.biosoft.mutationeffect.data.gene;

import java.util.ArrayList;
import java.util.List;

import ru.biosoft.mutationeffect.data.Interval;

public class Gene {
	public String id;
	public String name;
	public String chr;
	public Interval location;
	public List<Transcript> transcripts = new ArrayList<>();
	
	public Gene(String id)
	{
		this.id = id;
	}
	
	public void computeLocation()
	{
		int xMin = Integer.MAX_VALUE;
		int xMax = Integer.MIN_VALUE;
		for(Transcript t : transcripts)
		{
			if(t.getLocation().from < xMin)
				xMin = t.getLocation().from;
			if(t.getLocation().to > xMax)
				xMax = t.getLocation().to;
			if(chr != null && !chr.equals(t.chromosome))
				throw new IllegalStateException();
			chr = t.chromosome;
		}
		location = new Interval(xMin, xMax);
	}
	
	public boolean isOnPositiveStrand()
	{
		return transcripts.get(0).isOnPositiveStrand();
	}
	
}
