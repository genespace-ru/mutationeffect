package ru.biosoft.mutationeffect.calculators;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Genome;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.Transcript;
import ru.biosoft.mutationeffect.data.autopvs1.GenesAutoPVS1Orig;
import ru.biosoft.mutationeffect.data.autopvs1.PathogenicVariants;


public class StartLoss extends VariantAttributeCalculator {
	
	public static final String ATTR1_NAME = "ClosestPotentialInFrameStartCodon";//AltStartCodon.class, only if found
	public static final String ATTR2_NAME = "KnownAltStartCodons";//boolean, always for start_lost variant
	
	Genome genome;
	PathogenicVariants pathogenicVariants;
	GenesAutoPVS1Orig genes;
	
	@Override
	public void init(AppContext context) throws Exception {
		require(VEPCalculator.ATTR_NAME);
		genome = Data.getData(Genome.class, context);
		pathogenicVariants = Data.getData(PathogenicVariants.class, context);
		genes = Data.getData(GenesAutoPVS1Orig.class, context);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		//This calculator only applicable to start loss variants
		for(VariantAttribute<?> attr : r.variantAttributes)
			if(attr.name.equals(VEPCalculator.ATTR_NAME))
			{
				VEPResult vepResult = (VEPResult) attr.value;
				if(!vepResult.vepConsequence.equals("start_lost"))
					continue;
				knownAltStartCodons(vepResult, r);
				findClosestPotentialInFrameStartCodon(vepResult, r);
			}
	}

	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR1_NAME, ATTR2_NAME};
	}

	private void knownAltStartCodons(VEPResult vepResult, Result r) {
		List<Transcript> ts = genes.byGene.get(vepResult.transcript.gene);
		Set<Integer> startCodons = new HashSet<>();
		for(Transcript t : ts)
		{
			if(t.cdsStart == t.cdsEnd)//non-coding
				continue;
			int startPos = t.forwardStrand ? t.cdsStart : t.cdsEnd-1;
			startCodons.add(startPos);
		}
		boolean knownAltStartCodons = startCodons.size() > 1;
		r.variantAttributes.add(new VariantAttribute<>(ATTR2_NAME, knownAltStartCodons));
	}


	private void findClosestPotentialInFrameStartCodon(VEPResult r, Result res) {
		AltStartCodon altStart = findClosestPotentialStartCodon(r.transcript);
		if(altStart.cDNAPos == -1)//No potential alt start codon
			return;
		
		String chr = r.variant.chr;
		if(chr.startsWith("chr"))
			chr = chr.substring("chr".length());
		
		altStart.pathogenicVariantsUpstream = 0;
		for(Interval i : altStart.intervalsBefore)
			for(int x = i.start; x < i.end; x++)
			{
				String key = chr + ":" + x;
				Double count = pathogenicVariants.pathogenicDict.get("count").get(key);
				if(count != null)
					altStart.pathogenicVariantsUpstream += count;
			}
		res.variantAttributes.add(new VariantAttribute<>(ATTR1_NAME, altStart));
	}
	
	static class AltStartCodon implements JSONSerializable
	{
		int cDNAPos = -1;
		int genomicPos = -1;
		List<Interval> intervalsBefore = new ArrayList<>();
		int pathogenicVariantsUpstream;
		@Override
		public JsonValue toJSON() {
			return Json.createObjectBuilder()
			.add("cDNAPos", cDNAPos)
			.add("genomicPos", genomicPos)
			.add("pathogenicVariantsUpstream", pathogenicVariantsUpstream)
			.build();
		}
		@Override
		public void fromJSON(JsonValue json) {
			JsonObject obj = json.asJsonObject();
			cDNAPos = obj.getInt("cDNAPos");
			genomicPos = obj.getInt("genomicPos");
			pathogenicVariantsUpstream = obj.getInt("pathogenicVariantsUpstream");
		}
	}

	private AltStartCodon findClosestPotentialStartCodon(Transcript transcript) {
		byte[] codingSeq = transcript.getCodingSeq(genome.chromosomes);
		int altStartCodon = -1;
		int genomicPos = -1;
		List<Interval> altStartInterval = new ArrayList<>();
		
		for(int i = 3; i+2 < codingSeq.length; i+= 3)
		{
			String codon = new String(codingSeq, i, 3);
			if(codon.toUpperCase().equals("ATG"))
			{
				altStartCodon = i;
				break;
			}
		}
		if(altStartCodon != -1)
		{
			List<Interval> cdsList = transcript.getCDSList();
			int cdsSizeTmp = 0;
		
			if(transcript.forwardStrand)
			{
				for(Interval i : cdsList)
				{
					cdsSizeTmp += i.end - i.start;
					if(cdsSizeTmp > altStartCodon)
					{
						genomicPos = i.end - (cdsSizeTmp - altStartCodon);
						if(i.start < genomicPos)
							altStartInterval.add(new Interval(i.start, genomicPos));
						break;
					}else
						altStartInterval.add(i);
				}
				
			}else { //reverse strand
				Collections.reverse(cdsList);
				for(Interval i : cdsList)
				{
					cdsSizeTmp += i.end - i.start;
					if( cdsSizeTmp > altStartCodon)
					{
						genomicPos = i.start + (cdsSizeTmp - altStartCodon)-1;
						if(genomicPos+1 < i.end)
							altStartInterval.add(new Interval(genomicPos+1, i.end));
						break;
					}else
						altStartInterval.add(i);
				}
				Collections.reverse(altStartInterval);
			}
		}
		AltStartCodon res = new AltStartCodon();
		res.cDNAPos = altStartCodon;
		res.genomicPos = genomicPos;
		res.intervalsBefore = altStartInterval;
		return res;
	}
	

}
