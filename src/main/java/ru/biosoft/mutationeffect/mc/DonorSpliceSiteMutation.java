package ru.biosoft.mutationeffect.mc;

import ru.biosoft.mutationeffect.data.Interval;

//Donor is a splice site at 5' end of intron
public class DonorSpliceSiteMutation extends SpliceSiteMutation {
	
	@Override
	public Site createSiteFromJunction(Site junction) {
		//spliceSite here is a two bases at intron/exon junction [exonBase,intronBase] = [-1,+1]
		//for maxent score we need following bases [-3,-2,-1,+1,+2,+3,+4,+5,+6] ('+' here is intron bases, '-' exon bases)
		Interval location = new Interval(junction.location.from-2, junction.location.to+5);
		return new Site(junction.seq, location);
	}

	@Override
	public Interval junctionFromMotifLocation(Interval location) {
		if(location.getLength() != 9)
			throw new IllegalArgumentException();
		return new Interval(location.from+2,location.to-5);
	}

	@Override
	protected double getScore(byte[] motif) {
		return maxent.score5(motif);
	}

	@Override
	protected String getSiteType() {
		return DisruptedSpliceSite.TYPE_DONOR;
	}

	@Override
	public Interval getCoreInterval() {
		return new Interval(3,4);
	}

	@Override
	public String getCanonicalCore() {
		return "GT";
	}


	
}
