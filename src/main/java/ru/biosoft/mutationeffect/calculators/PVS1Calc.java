package ru.biosoft.mutationeffect.calculators;

import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.ACMGStrength;
import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.LOFAreFrequentInPopulationCalc.LOFAreFrequentInPopulation;
import ru.biosoft.mutationeffect.calculators.NMDCalc.NMD;
import ru.biosoft.mutationeffect.calculators.StartLoss.AltStartCodon;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.autopvs1.PVS1Levels;

//Gene-centric attribute (Variant,Gene)->PVS1
public class PVS1Calc extends VariantAttributeCalculator {
	
	public static final String ATTR_NAME = "PVS1";

	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}
	
	private PVS1Levels pvs1Levels;
	
	@Override
	public void init(AppContext context) throws Exception {
		require(VEPCalculator.ATTR_NAME);
		require(NMDCalc.ATTR_NMD);
		require(SpliceVariantPreservesReadingFrameCalc.ATTR_NAME);
		require(SpliceVariantLeadsToNMDCalc.ATTR_NAME);
		require(SpliceVariantIsCriticalToProteinFunction.ATTR_NAME);
		require(PercentOfProteinRemovedBySpliceVariant.ATTR_NAME);
		require(StartLoss.ATTR1_NAME);
		require(PercentOfProteinRemoved.ATTR_NAME);
		require(LOFAreFrequentInPopulationCalc.ATTR_NAME);
		require(FunctionalRegion.ATTR_NAME);
		require(NMDCalc.ATTR_NMD);
		
		pvs1Levels = Data.getData(PVS1Levels.class, context);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		PVS1Result pvs1 = new PVS1Result();
		verify(r, pvs1);
		adjust(r, pvs1);	
		r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, pvs1));
	}
	

	public static class PVS1Result  implements JSONSerializable{
		public String criterion = "na";
		public ACMGStrength strength_raw = ACMGStrength.UNSET;
		public ACMGStrength strength = ACMGStrength.UNSET;
		public String geneId;
		
		@Override
		public JsonValue toJSON() {
			JsonObjectBuilder builder = Json.createObjectBuilder()
				.add("criterion", criterion)
				.add("strength_raw", strength_raw.name())
				.add("strength", strength.name());
			if(geneId != null)
				builder.add("gene", geneId);
			return builder.build();
		}
		public void fromJSON(JsonValue json) {
			JsonObject o = (JsonObject) json;
			geneId = o.getString("geneId");
			criterion = o.getString("criterion");
			strength_raw = ACMGStrength.valueOf(o.getString("strength_raw"));
			strength = ACMGStrength.valueOf(o.getString("strength"));
		}
	}

	
	private void adjust(Result r, PVS1Result res) {
		//TODO: downgrading to UNSET doesn't make sense
		//keep currently for compatibility with autopvs1
		if(res.strength_raw.ordinal() <= ACMGStrength.UNMET.ordinal())
		{
			res.strength = ACMGStrength.UNSET;//TODO: should be UNMET
			return;
		}
		String geneName = res.geneId;
		if(geneName.equals("MYH7"))
		{
			if(res.strength_raw.compareTo(ACMGStrength.MODERATE) >= 0)
				res.strength = ACMGStrength.MODERATE;
			else
				res.strength = res.strength_raw;
		}
		else if(pvs1Levels.gene2Level.containsKey(geneName))
		{
			String level = pvs1Levels.gene2Level.get(geneName);
			switch(level)
			{
			case "L0": res.strength = res.strength_raw; break;
			case "L1": res.strength = res.strength_raw.downgrade(1); break;
			case "L2": res.strength = res.strength_raw.downgrade(2); break;
			case "L3": res.strength = ACMGStrength.UNMET; break;
			default://L1E,L2E,L3E not handled ???
				res.strength = ACMGStrength.UNSET;//TODO: should be UNMET???
			}
		}else
		{
			res.strength = ACMGStrength.UNSET;//TODO: should be UNMET???
		}
	}


	private void verify(Result r, PVS1Result pvs1) {
		List<VEPResult> veps = r.getAll(VEPCalculator.ATTR_NAME, VEPResult.class);
		VEPResult vep;
		if(veps.isEmpty())
		{
			pvs1.strength_raw = ACMGStrength.UNMET;
			pvs1.criterion = "NF6";
			return;
		}else if(veps.size() == 1)
		{
			vep = veps.get(0);
		}else
		{
			throw new IllegalStateException("PVS1 assume single VEP result per variant");
		}
		
		pvs1.geneId = vep.geneSymbol;
		
		if(vep.transcript.cdsStart == vep.transcript.cdsEnd)//non-coding transcript
		{
			pvs1.strength_raw = ACMGStrength.UNMET;
			pvs1.criterion = "NF0";
			return;
		}
		switch(vep.vepConsequence)
		{
		case "stop_gained": case "frameshift":
			if(specialCase1(vep, pvs1))
				return;
			if(isNMDTarget(r))
			{
				if(isBiologicallyRelevant(r))
				{
					pvs1.criterion = "NF1";
					pvs1.strength_raw = ACMGStrength.VERY_STRONG;
				}
				else
				{
					pvs1.criterion = "NF2";
					pvs1.strength_raw = ACMGStrength.UNMET;
				}
			}else
			{
				if(isCriticalToProteinFunction(r))
				{
					pvs1.criterion = "NF3";
					pvs1.strength_raw = ACMGStrength.STRONG;
				}else
				{
					//Role of region in protein function is unknown
					if(exonLOFAreFrequentInPop(r) || !isBiologicallyRelevant(r))
					{
						pvs1.criterion = "NF4";
						pvs1.strength_raw = ACMGStrength.UNMET;
					}else if(removesMoreThen10PercentOfProtein(r))
					{
						pvs1.criterion = "NF5";
						pvs1.strength_raw = ACMGStrength.STRONG;
					}else
					{
						pvs1.criterion = "NF6";
						pvs1.strength_raw = ACMGStrength.MODERATE;
					}
				}
			}
			break;
		case "splice_donor": case "splice_acceptor":
			if(specialCase2(vep, pvs1) || specialCase3(vep, pvs1))
				return;
			splicing(r, pvs1);
			break;
		case "start_lost":
			startCodon(r, pvs1);
			break;
			//deletion and duplication branches absent??? see PVS1 paper
		default:
				pvs1.criterion = "IC5";
				pvs1.strength_raw = ACMGStrength.UNMET;
		}
	}

	private void splicing(Result r, PVS1Result pvs1) {
		Boolean preservesReadingFrame = r.get(SpliceVariantPreservesReadingFrameCalc.ATTR_NAME);
		Boolean undergoNMD = r.get(SpliceVariantLeadsToNMDCalc.ATTR_NAME);
		
		FunctionalRegion.Result functionalRegion = r.get(SpliceVariantIsCriticalToProteinFunction.ATTR_NAME);
		boolean isCriticalToProteinFunction = functionalRegion.isFunctional;
		
		double percentOfProteinRemoved = r.get(PercentOfProteinRemovedBySpliceVariant.ATTR_NAME);
		
		if(preservesReadingFrame)
		{
			if(isCriticalToProteinFunction)
			{
				pvs1.criterion = "SS10";
				pvs1.strength_raw = ACMGStrength.STRONG;
			}else if(exonLOFAreFrequentInPop(r) || !isBiologicallyRelevant(r))
			{
				pvs1.criterion = "SS7";
				pvs1.strength_raw = ACMGStrength.UNMET;
			}else if(percentOfProteinRemoved > 10)
			{
				pvs1.criterion = "SS8";
				pvs1.strength_raw = ACMGStrength.STRONG;
				
			}else
			{
				pvs1.criterion = "SS9";
				pvs1.strength_raw = ACMGStrength.MODERATE;
			}
		}else if(undergoNMD)
		{
			if(isBiologicallyRelevant(r))
			{
				pvs1.criterion = "SS1";
				pvs1.strength_raw = ACMGStrength.VERY_STRONG;
			}else
			{
				pvs1.criterion = "SS2";
				pvs1.strength_raw = ACMGStrength.UNMET;
			}
		}
		else
		{
			if(isCriticalToProteinFunction)
			{
				pvs1.criterion = "SS3";
				pvs1.strength_raw = ACMGStrength.STRONG;
			}else if(exonLOFAreFrequentInPop(r) || !isBiologicallyRelevant(r))
			{
				pvs1.criterion = "SS4";
				pvs1.strength_raw = ACMGStrength.UNMET;
			}else if(percentOfProteinRemoved > 10)
			{
				pvs1.criterion = "SS5";
				pvs1.strength_raw = ACMGStrength.STRONG;
			}else
			{
				pvs1.criterion = "SS6";
				pvs1.strength_raw = ACMGStrength.MODERATE;
			}
		}
	}

	private void startCodon(Result r, PVS1Result pvs1) {
		
		//This code is distinct from PVS1 ACMG/AMP 2018 paper
		//But according to autopvs1
		AltStartCodon altStart = r.get(StartLoss.ATTR1_NAME);
		if(altStart.cDNAPos == -1)//No alt starts
		{
			pvs1.strength_raw = ACMGStrength.VERY_STRONG;
			pvs1.criterion = "IC0";
			return;
		}
		
		double variantScore = altStart.pathogenicVariantsUpstream;
		
		if(variantScore < 1)
		{
			pvs1.strength_raw = ACMGStrength.SUPPORTING;
			pvs1.criterion = "IC4";
		}else if(variantScore <= 3)
		{
			pvs1.strength_raw = ACMGStrength.MODERATE;
			pvs1.criterion = "IC3";
		}else if(variantScore <= 6)
		{
			pvs1.strength_raw = ACMGStrength.STRONG;
			pvs1.criterion = "IC2";
		}else {
			pvs1.strength_raw = ACMGStrength.VERY_STRONG;
			pvs1.criterion = "IC1";
		}
		
	}

	private boolean specialCase3(VEPResult vep, PVS1Result pvs1) {
		if(vep.transcript.gene.equals("CDH1"))
		{
			pvs1.criterion = "CDH1";
			pvs1.strength_raw = ACMGStrength.STRONG;
			return true;
		}
		return false;
	}

	private boolean specialCase2(VEPResult vep, PVS1Result pvs1) {
		if(vep.transcript.gene.equals("PTEN"))
		{
			Pattern p = Pattern.compile("c[.]([0-9]+)");
			Matcher m = p.matcher(vep.hgvs_c);
			if(m.find())
			{
				int pos = Integer.parseInt(m.group(1));
				pos /= 3;
				if(pos < 374)
				{
					pvs1.criterion = "PTEN";
					pvs1.strength_raw = ACMGStrength.VERY_STRONG;
					return true;
				}
			}
		}
		return false;
	}

	private boolean specialCase1(VEPResult vep, PVS1Result pvs1) {
		if(vep.transcript.gene.equals("PTEN") && NMDCalc.get_pHGVS_termination(vep.hgvs_p) < 374)//Any nonsense or truncation to shorter then 374?
		{
			pvs1.criterion = "PTEN";
			pvs1.strength_raw = ACMGStrength.VERY_STRONG;
			return true;
		}
		return false;
	}

	private boolean removesMoreThen10PercentOfProtein(Result r) {
		Double percent = r.get(PercentOfProteinRemoved.ATTR_NAME);
		return percent > 10;
	}

	private boolean exonLOFAreFrequentInPop(Result r) {
		LOFAreFrequentInPopulation lofAreFrequent = r.get(LOFAreFrequentInPopulationCalc.ATTR_NAME);
		return lofAreFrequent.value;
	}

	private boolean isCriticalToProteinFunction(Result r) {
		FunctionalRegion.Result functionalRegion = r.get(FunctionalRegion.ATTR_NAME);
		return functionalRegion.isFunctional;
	}

	private boolean isNMDTarget(Result r) {
		NMD nmd = r.get(NMDCalc.ATTR_NMD);
		return nmd.isNMDTarget;
	}

	private boolean isBiologicallyRelevant(Result r) {
		//Here we should actually check that mutation occurs in the region(exon) that is present in all "biologically relevant transcripts".
		//Otherwise variant may not have any effect (protein will be expressed from alternatively spliced transcript)
		
		//Better: check that there is no "biologically relevant" transcript that is broken by this mutation
		
		return true;
	}
}
