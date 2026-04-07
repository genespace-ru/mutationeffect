package ru.biosoft.mutationeffect.mc;

import ru.biosoft.mutationeffect.data.Interval;

//Acceptor is a splice site at 3' end of intron
public class AcceptorSpliceSiteMutation extends SpliceSiteMutation {
	
	@Override
	public Site createSiteFromJunction(Site junction) {
		//spliceSite here is a two bases at exon/intron junction [intronBase,exonBase] = [-1,+1]
		//for maxent score we need following bases [-20,-19,...,-3,-2,-1,+1,+2,+3] ('-' here is intron bases, '+' exon bases)
		Interval location = new Interval(junction.location.from-2, junction.location.to+5);
		return new Site(junction.seq, location);
	}

	@Override
	public Interval junctionFromMotifLocation(Interval location) {
		if(location.getLength() != 9)
			throw new IllegalArgumentException();
		return new Interval(location.from+19,location.to-2);
	}

	@Override
	protected double getScore(byte[] motif) {
		return maxent.score3(motif);
	}

	@Override
	protected String getSiteType() {
		return DisruptedSpliceSite.TYPE_ACCEPTOR;
	}

	@Override
	public Interval getCoreInterval() {
		return new Interval(18,19);
	}

	@Override
	public String getCanonicalCore() {
		return "AG";
	}
	
}
