package ru.biosoft.mutationeffect.mc;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.coord_mapping.CoordinateMapping;
import ru.biosoft.mutationeffect.data.sequence.Sequence;

public abstract class SiteMutation<D extends DisruptedSite, CrypticSite> {
	public void init(AppContext context) throws Exception {};
	
	public List<D> preservedSites = new ArrayList<>();
	public List<D> disruptedSites = new ArrayList<>();
	public List<CrypticSite> crypticSites = new ArrayList<>();
	
	public void consider(Site ref, CoordinateMapping ref2alt, Sequence altChr)
	{
		preservedSites.clear();
		disruptedSites.clear();
		crypticSites.clear();
		
		Collection<Integer> altPositions = ref2alt.mapInterval(ref.location);
		
		for (Integer pos : altPositions) {
			Site alt = new Site(altChr, new Interval(pos, pos + ref.location.getLength() - 1));
			D dss = isDisrupted(ref, alt);
			if (dss.isDisrupted)
				disruptedSites.add(dss);
			else
				preservedSites.add(dss);
		}

		if(preservedSites.isEmpty())
		{
			findCrypticSites(ref, ref2alt, altChr);
		}
	}
	
	private void findCrypticSites(Site ref, CoordinateMapping ref2alt, Sequence altChr) {
		int min=Integer.MAX_VALUE,max=-1;
		for(D ds : disruptedSites)
		{
			int x = ds.altSite.location.from;
			if(x < min)
				x = min;
			if(x > max)
				x = max;
		}
		if(min==Integer.MAX_VALUE)
		{
			min = ref2alt.getL(ref.location.from);
			max = ref2alt.getR(ref.location.from);
		}
		
		Interval searchBounds = getCrypticSiteSearchBounds();
		min += searchBounds.from;
		max += searchBounds.to;
		
		for(int x = min; x <= max; x++)
		{
			Site cryptic = new Site(altChr, new Interval(x, x + ref.location.getLength()));
			CrypticSite cs = isCryptic(cryptic, disruptedSites.get(0));
			if(cs != null)
				crypticSites.add(cs);
		}
	}

	//Check whether ref site was disrupted due to this mutation (into the alt) 
	protected abstract D isDisrupted(Site ref, Site alt);
		
	//CrypticSite is a site at some other location that can take over the function of ref (in terms of sequence content, not location)
	//TODO: Here we don't actually need full ds, only reference scores.
	protected abstract CrypticSite isCryptic(Site cryptic, D ds);
	
	
	protected abstract Interval getCrypticSiteSearchBounds();
}
