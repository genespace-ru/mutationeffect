package ru.biosoft.mutationeffect.calculators.vep;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.autopvs1.GeneTrans;
import ru.biosoft.mutationeffect.data.autopvs1.GenesAutoPVS1Orig;


public class VEPCalculator extends VariantAttributeCalculator {
	
	public static final String ATTR_NAME = "VEP";
	
	private AppContext context;
	private String vepCache, vepAssembly;
	private String outputFolder;
	
	//Data
	private GeneTrans dataGeneTrans;
	private GenesAutoPVS1Orig genes;
	
	@Override
	public void init(AppContext context) throws Exception {
		this.context = context;
		
		vepCache = context.config.dataFolderConfig.get("vep.cache");
		if(vepCache == null)
			vepCache = System.getProperty("user.home") + "/" + ".vep";
		if(!Files.exists(Paths.get(vepCache)))
			throw new FileNotFoundException(vepCache);
		
		vepAssembly = context.config.dataFolderConfig.get("vep.assembly");
		
		outputFolder = context.params.outputFolder;
		
		dataGeneTrans = Data.getData(GeneTrans.class, context);
		genes = Data.getData(GenesAutoPVS1Orig.class, context);
	}

	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		throw new UnsupportedOperationException();
	}
	
	@Override
	public void calculateBatch(List<Variant> vs, List<Result> rs) throws Exception {
		if(rs.size() != vs.size())
			throw new IllegalArgumentException();
		indexVariants(vs);
		prepareVCFforVEP(vs);
		runVEP();
		Map<String, List<VEPResult>> allVEP = readVEP();
		List<VEPResult> filteredVEP = filterVEP(allVEP);
		makeResults(filteredVEP, vs, rs);
	}
	
	private void makeResults(List<VEPResult> filteredVEP, List<Variant> vs, List<Result> rs) {
		Map<String, List<VEPResult>> byVarId = new HashMap<>();
		for(VEPResult r : filteredVEP)
			byVarId.computeIfAbsent(r.variationId, k->new ArrayList<>()).add(r);
		for(int i = 0; i < vs.size(); i++)
		{
			Variant v = vs.get(i);
			Result r = rs.get(i);
			List<VEPResult> vResults = byVarId.get(String.valueOf(v.autoId));
			if(vResults == null)//no vep results for v
				continue;
			for(VEPResult vr : vResults)
			{
				VariantAttribute<VEPResult> attr = new VariantAttribute<>(ATTR_NAME, vr);
				attr.error = vr.error;
				r.variantAttributes.add(attr);
			}
		}
	}

	Map<String, Variant> snpsById;
	private void indexVariants(List<Variant> vs) {
		snpsById = new LinkedHashMap<>();
		for(Variant v : vs)
			snpsById.put(String.valueOf(v.autoId), v);
	}

	private File vcfForVEP;
	private void prepareVCFforVEP(List<Variant> snps) throws IOException {
		vcfForVEP = new File(outputFolder, "vep_input.vcf");
		BufferedWriter writer = new BufferedWriter(new FileWriter(vcfForVEP));
		writer.append("##fileformat=VCFv4.2\n");
		writer.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
		for(Variant r : snps)
		{
			writer.append(r.chr).append('\t')
			.append(String.valueOf(r.pos+1)).append('\t')
			.append(String.valueOf(r.autoId)).append('\t')
			.append(r.ref).append('\t')
			.append(r.alt).append('\t')
			.append('.').append('\t') //QUAL
			.append("PASS").append('\t') // FILTER
			.append('.') //INFO
			.append('\n');
		}
		writer.close();
	}
	
	
	File vepOutput;
	private void runVEP() throws Exception {
		vepOutput = new File(outputFolder, "vep_output.txt");
		
		if(context.params.providedVEPResults != null)
		{
			Files.copy(Paths.get(context.params.providedVEPResults), vepOutput.toPath());
			return;
		}
		
		List<String> vepCommand = new ArrayList<>();
		vepCommand.add("vep");
		vepCommand.add("--offline");
		vepCommand.add("--refseq");
		vepCommand.add("--use_given_ref");
		vepCommand.add("--dir_cache");
		vepCommand.add(vepCache);
		vepCommand.add("--species");
		vepCommand.add("homo_sapiens");
		vepCommand.add("--assembly");
		vepCommand.add(vepAssembly);
		vepCommand.add("--fork");
		vepCommand.add("4");
		vepCommand.add("--canonical");
		vepCommand.add("--flag_pick");
		vepCommand.add("--hgvs");
		vepCommand.add("--hgvsg");
		vepCommand.add("--symbol");
		vepCommand.add("--distance");
		vepCommand.add("500");
		vepCommand.add("--exclude_predicted");//When using the RefSeq or merged cache, exclude predicted transcripts (i.e. those with identifiers beginning with "XM_" or "XR_")
		vepCommand.add("--lookup_ref");//I think --check-ref will be more robust
		vepCommand.add("--numbers");
		vepCommand.add("--force");
		vepCommand.add("--input_file");
		vepCommand.add(vcfForVEP.getPath());
		vepCommand.add("--output_file");
		vepCommand.add(vepOutput.getPath());
		vepCommand.add("--no_stats");
		vepCommand.add("--tab");
		vepCommand.add("--fields");
		vepCommand.add("Uploaded_variation,SYMBOL,Feature,CANONICAL,PICK,Consequence,HGVSc,HGVSp,HGVSg,EXON,INTRON");
		
		context.getLogger().info("Starting vep");
		context.getLogger().info(String.join(" ", vepCommand));
		
		ProcessBuilder pb = new ProcessBuilder(vepCommand);
		pb.redirectOutput(new File(outputFolder, "vep.stdout"));
		pb.redirectError(new File(outputFolder, "vep.stderr"));
		Process proc = pb.start();
		int exitCode = proc.waitFor();
		if(exitCode != 0)
			throw new RuntimeException("vep exit with " + exitCode);
	}
	
	//VEP outputs all consequences for all transcripts overlapping variant
	//Here we choose only one transcript and one consequence for further analysis.
	//TODO: I don't like idea to ignore effect on 'other transcripts'.
	//TODO: if variant affects multiple genes here we use only one arbitrary
	private List<VEPResult> filterVEP(Map<String, List<VEPResult>> allVEPResuls)
	{
		List<VEPResult> filteredVEPResults = new ArrayList<>();
		for(List<VEPResult> rs : allVEPResuls.values())
		{
			VEPResult finalVEPResult = null;
			for(VEPResult r : rs)
			{
				if(r.error != null)
					finalVEPResult = r;//propagate error
			}
			if (finalVEPResult == null) {
				List<VEPResult> finalChoose = new ArrayList<>();
				for (VEPResult r : rs) {
					String mainTranscript = dataGeneTrans.gene2Trans.get(r.geneSymbol);
					if (mainTranscript == null) {
						context.getLogger().warning("No main transcript for gene " + r.geneSymbol);
						continue;
					}
					String transcriptNoVersion = r.transcriptId.split("[.]")[0];
					String mainTranscriptNoVersion = mainTranscript.split("[.]")[0];
					if (r.transcriptId.equals(mainTranscript) || transcriptNoVersion.equals(mainTranscriptNoVersion))
						finalChoose.add(r);
				}

				if (finalChoose.size() > 1) {
					for (VEPResult r : finalChoose)
						if (r.pick.equals("1"))
							finalVEPResult = r;// What if many picked transcripts? Better to check it than selecting
												// arbitrary result
					if (finalVEPResult == null) {
						finalVEPResult = finalChoose.get(0);// Why there is no pick? Better to throw exception.
						context.getLogger().warning("No 'pick' attribute for " + finalVEPResult.variationId
								+ ", will select arbitrary VEP result");
					}
				} else if (finalChoose.size() == 1) {
					finalVEPResult = finalChoose.get(0);
				} else {
					finalVEPResult = rs.get(0);// arbitrary selection???
					context.getLogger().warning("No VEP results for main transcript, variant_id= "
							+ finalVEPResult.variationId + ", will select arbitrary VEP result");
				}
			}
			filteredVEPResults.add(finalVEPResult);
		}
		return filteredVEPResults;
	}
	
	//return VEPResult grouped by variationId (autoId)
	private Map<String, List<VEPResult>> readVEP() throws IOException {
		try (BufferedReader reader = new BufferedReader(new FileReader(vepOutput))) {
			String line;
			String[] header;
			Map<String, Integer> colIdx = new HashMap<>();
			Map<String, List<VEPResult>> vepResultsByVarId = new HashMap<>();
			while ((line = reader.readLine()) != null) {
				if (line.startsWith("##"))
					continue;
				if (line.startsWith("#")) {
					header = line.split("\t");
					header[0] = header[0].substring(1);// remove #
					for (int i = 0; i < header.length; i++)
						colIdx.put(header[i], i);
					continue;
				}
				String[] parts = line.split("\t");
				VEPResult vep = new VEPResult();
				vep.variationId = parts[colIdx.get("Uploaded_variation")];
				vep.geneSymbol = parts[colIdx.get("SYMBOL")];
				vep.transcriptId = parts[colIdx.get("Feature")];
				vep.canonical = parts[colIdx.get("CANONICAL")].equals("YES");
				vep.pick = parts[colIdx.get("PICK")];
				vep.vepConsequence = parts[colIdx.get("Consequence")].replace("_variant", "");// ???
				vep.hgvs_c = parts[colIdx.get("HGVSc")];
				vep.hgvs_p = parts[colIdx.get("HGVSp")].replace("%3D", "=");// ???
				vep.hgvs_g = parts[colIdx.get("HGVSg")];
				vep.exon = parts[colIdx.get("EXON")];
				vep.intron = parts[colIdx.get("INTRON")];
				vep.variant = snpsById.get(vep.variationId);
				if (vep.variant == null)
					vep.error = new RuntimeException("Unexpected variant id in VEP results: " + vep.variationId);
				if (vep.transcriptId.equals("-"))// ignore intergenic variants reported by VEP
					continue;
				vep.transcript = genes.byTranscriptId.get(vep.transcriptId);
				if(vep.transcript == null)
					vep.error = new RuntimeException("Unknown transcript in VEP result: " + vep.transcriptId);
				//TODO: fixGeneSymbol(vep);
				vepResultsByVarId.computeIfAbsent(vep.variationId, k -> new ArrayList<>()).add(vep);
			}
			return vepResultsByVarId;
		}
		
		
	}



	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}

}
