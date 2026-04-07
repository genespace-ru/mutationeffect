package ru.biosoft.mutationeffect.mc;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.Maxent;
import ru.biosoft.mutationeffect.data.sequence.Sequence;
import ru.biosoft.mutationeffect.data.sequence.SequenceIndexOutOfBoundsException;
import ru.biosoft.mutationeffect.data.sequence.SubSequence;

public abstract class SpliceSiteMutation extends SiteMutation<DisruptedSpliceSite, CrypticSpliceSite> {
	
	Maxent maxent;
	
	public void init(AppContext context) throws Exception
	{
		maxent = Data.getData(Maxent.class, context);
	}
	
	
	protected double getScoreThreshold()
	{
		return 3;
	}
	protected double getPercentThreshold()
	{
		return 0.7;
	}
	
	protected abstract double getScore(byte[] motif);
	protected abstract String getSiteType();
	
	public abstract Site createSiteFromJunction(Site junction);
	public abstract Interval junctionFromMotifLocation(Interval location);

	
	@Override
	public DisruptedSpliceSite isDisrupted(Site ref, Site alt) {
		DisruptedSpliceSite dss = new DisruptedSpliceSite();
		dss.type = getSiteType(); 

		dss.refSite = ref;
		dss.refseqMotif = extractMotifSequence(ref.seq, ref.location);
		
		dss.altSite = alt;
		try {
			dss.altseqMotif = extractMotifSequence(alt.seq, dss.altSite.location);
		} catch(SequenceIndexOutOfBoundsException e) {
			//motif didn't fit into chromosome bounds
			dss.isDisrupted = true;
			dss.altseqMotif = new byte[0];
			return dss;
		}
		
		dss.maxentRefScore = getScore(dss.refseqMotif);
		dss.maxentAltScore = getScore(dss.altseqMotif);
		dss.maxentFoldChange = dss.maxentAltScore / dss.maxentRefScore;

		dss.maxentRefScore = Math.round(dss.maxentRefScore * 100) / 100d;
		dss.maxentAltScore = Math.round(dss.maxentAltScore * 100) / 100d;
		dss.maxentFoldChange = Math.round(dss.maxentFoldChange * 100) / 100d;
		
		decideIsDisrupted(dss);
		return dss;
	}
	

	@Override
	protected Interval getCrypticSiteSearchBounds() {
		return new Interval(-50, 50);
	}

	
	@Override
	public CrypticSpliceSite isCryptic(Site cryptic, DisruptedSpliceSite dss) {
		
		CrypticSpliceSite css = new CrypticSpliceSite();
		
		try {
			css.motif = extractMotifSequence(cryptic.seq, cryptic.location);
		} catch(SequenceIndexOutOfBoundsException e) {
			//motif didn't fit into chromosome bounds
			return null;
		}
		css.maxentscore = getScore(css.motif);
		
		Interval coreInterval = getCoreInterval();
		String core = new String(css.motif, coreInterval.from, coreInterval.getLength());
		String refCore = new String(dss.refseqMotif, coreInterval.from, coreInterval.getLength());
		
		
		//This condition is from autopvs1
		if ((core.equals(getCanonicalCore()) || core.equals(refCore)) && css.maxentscore > 1
				&& (css.maxentscore > getScoreThreshold() //should be >= to be in concordance with DisruptedSpliceSiteCalc?
						|| css.maxentscore / dss.maxentRefScore >= getPercentThreshold()))
			return css;
		return null;
	}

	
	private byte[] extractMotifSequence(Sequence chrSeq, Interval motifLocation)
	{
		SubSequence subseq = chrSeq.subseq(motifLocation);
		byte[] res = subseq.getBytes();
		formatMotif(res);
		return res;
	}
	
	private void decideIsDisrupted(DisruptedSpliceSite res) {
		res.isDisrupted = (res.maxentFoldChange < getPercentThreshold() && res.maxentAltScore < getScoreThreshold());
	}
	
	public abstract Interval getCoreInterval();
	public abstract String getCanonicalCore();
	
	
	public void formatMotif(byte[] seq) {
		if(seq == null)
			return;
		Interval core = getCoreInterval();
		for (int i = 0; i < seq.length; i++) {
			byte c = seq[i];
			if (i >= core.from && i <= core.to)
				c = (byte) Character.toUpperCase((char) c);
			else
				c = (byte) Character.toLowerCase((char) c);
			seq[i] = c;
		}
	}
	
}
