package ru.biosoft.mutationeffect.calculators;

import java.util.List;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;

public class PercentOfProteinRemovedBySpliceVariant extends VariantAttributeCalculator {
	
	public static final String ATTR_NAME = "PercentOfProteinRemovedBySpliceVariant";//Double

	@Override
	public void init(AppContext context) throws Exception {
		require(DisruptedSpliceSiteCalc.ATTR_NAME);
		require(CrypticSpliceSiteCalc.ATTR_NAME);
		require(ExonSkippingCalc.ATTR_NAME);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		List<DisruptedSpliceSite> spliceSites = r.getAll(DisruptedSpliceSiteCalc.ATTR_NAME, DisruptedSpliceSite.class);
		for(DisruptedSpliceSite dss : spliceSites)
		{
			double percent = percentOfProteinRemoved(dss);
			dss.percentOfProteinRemoved = percent;
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, percent));
		}
	}
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String [] {ATTR_NAME};
	}
	
	public double percentOfProteinRemoved(DisruptedSpliceSite dss) {
		if(!dss.isDisrupted)
			return 0;
		if (dss.crypticSpliceSite.exists) {
			int removed;
			if (dss.transcript.forwardStrand) {
				if(dss.type.equals("donor"))
				{
					removed = dss.refseq_start - dss.crypticSpliceSite.pos;
				}else
				{
					removed = dss.crypticSpliceSite.pos - dss.refseq_start;
				}
			} else {
				if(dss.type.equals("donor"))
				{
					removed = dss.crypticSpliceSite.pos - dss.refseq_start;
				}else
				{
					removed = dss.refseq_start - dss.crypticSpliceSite.pos;
				}
			}
			if(removed < 0)//negative means extension
				removed = 0;
			return ((double)removed)*100 / dss.transcript.getCDSLength();
		} else if(dss.exonSkipping.occurs)
			return dss.exonSkipping.skippedCodingLength *100d / dss.transcript.getCDSLength();
		else
			throw new AssertionError();
	}

}
