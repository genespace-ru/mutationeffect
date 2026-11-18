package ru.biosoft.mutationeffect.calculators;

import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

import javax.json.Json;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;

//Nonsense mediated decay.
//TODO: handle multiple transcripts
//TODO: per transcript results + summary result (anyNMD + allNMD)
public class NMDCalc extends VariantAttributeCalculator {
	
	public static final String ATTR_NMD = "NMD";//NMD.class, for stop_gained and frameshift variants
	
	AppContext context;
	
	@Override
	public void init(AppContext context) throws Exception {
		this.context = context;
		require(VEPCalculator.ATTR_NAME);
	}
	
	public static class NMD implements JSONSerializable
	{
		public boolean isNMDTarget;
		public VEPResult vep;//TODO: We should link to transcript and not to the vepResult

		@Override
		public JsonValue toJSON() {
			return Json.createObjectBuilder()
					.add("isNMDTarget", isNMDTarget)
					.add("transcript", vep.transcriptId)
					.build();
		}
	}
	

	@Override
	public void calculate(Variant v, Result r) throws Exception {
		for (VEPResult vepResult : r.getAll(VEPCalculator.ATTR_NAME, VEPResult.class)) {
			NMD nmd = new NMD();
			nmd.vep = vepResult;
			nmd.isNMDTarget = isNMDTarget(vepResult, v);
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NMD, nmd));
		}
	}


	private Boolean isNMDTarget(VEPResult vep, Variant v) {
		if(!vep.vepConsequence.equals("stop_gained") && !vep.vepConsequence.equals("frameshift"))
			return false;//here we didn't handle transcript shortening due to splice site mutation???
		//stop_loss not handled here ???
		//transcript truncation due to large deletOion not handled here ???
		
		//if(trans.gene.equals("GJB2"))
			//return true;//Any mutation in this gene leads to NMD??? See https://pmc.ncbi.nlm.nih.gov/articles/PMC11021044/. We should check at least that mutation cause premature stop codon. 
		int newStopCodon = get_pHGVS_termination(vep.hgvs_p);//???can be -1s
		if(newStopCodon < 0)
			return false;//vep didn't tell us new stop codon location ???
		List<Integer> cdsSizes = vep.transcript.getCDSSizes().stream().filter(l->l>0).collect(Collectors.toList());
		if(cdsSizes.size() <= 1)
			return false;
		int nmdCutoff = 0;
		for(int i = 0; i < cdsSizes.size() - 1; i++)//except last exon
			nmdCutoff += cdsSizes.get(i);
		//subtract 50bp of penultimate exon (or the whole exon if shorter then 50bp)
		nmdCutoff -= Math.min(cdsSizes.get(cdsSizes.size()-2), 50);
		
		return newStopCodon * 3 <= nmdCutoff;
	}
	
	public static int get_pHGVS_termination(String pHGVS) {
		//Парсинг hgvs запутанный, не проще ли посчитать длину нового CDS напрямую?
		if(pHGVS.contains("fs"))
		{
			Pattern pattern1 = Pattern.compile("p[.][^0-9]+([0-9]+)[^0-9]+fs([*]|X|Ter)([0-9]+)");
			Pattern pattern2 = Pattern.compile("p[.][^0-9]+([0-9]+)fs");
			Matcher m1 = pattern1.matcher(pHGVS);
			Matcher m2 = pattern2.matcher(pHGVS);
			if(m1.find())
			{
				return Integer.parseInt(m1.group(1)) + Integer.parseInt(m1.group(3));
			}else if(m2.find())
			{
				return Integer.parseInt(m2.group(1));
			}
			else
				return -1;
		}else if(pHGVS.contains("*") || pHGVS.contains("X") || pHGVS.contains("Ter"))
		{
			Pattern pattern = Pattern.compile("p[.][^0-9]+([0-9]+)([*]|X|Ter)");
		    Matcher matcher = pattern.matcher(pHGVS);
		    if(matcher.find())//???find or matches
		    	return Integer.parseInt(matcher.group(1));
		    return -1;

		}
		else
			return -1;
	}



	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NMD};
	}

}
