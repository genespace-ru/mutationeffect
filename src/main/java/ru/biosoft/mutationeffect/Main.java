package ru.biosoft.mutationeffect;

import java.io.BufferedWriter;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;
import javax.json.JsonWriter;
import javax.json.JsonWriterFactory;
import javax.json.stream.JsonGenerator;

import org.apache.commons.cli.CommandLine;
import org.apache.commons.cli.CommandLineParser;
import org.apache.commons.cli.DefaultParser;
import org.apache.commons.cli.HelpFormatter;
import org.apache.commons.cli.Option;
import org.apache.commons.cli.Options;
import org.apache.commons.cli.ParseException;

import ru.biosoft.mutationeffect.VariantAttributeCalculator.Result;
import ru.biosoft.mutationeffect.calculators.PVS1Calc;
import ru.biosoft.mutationeffect.calculators.PVS1Calc.PVS1Result;
import ru.biosoft.mutationeffect.data.ChrAlias;
import ru.biosoft.mutationeffect.data.Data;

public class Main {
	public static void main(String[] args) throws Exception {
		Main main = new Main();
		main.run(args);
	}
	
	private AppContext context;
	
	public void run(String[] args) throws Exception
	{
		context = createContextForCommandLineApp(args);
		initOutputFolder();
		CalculatorRegistry registry = new CalculatorRegistry();
		List<VariantAttributeCalculator> calcs = registry.getCalculators();
		List<Variant> variants = loadVariants();
		List<Result> results = VariantAttributeCalculator.calculateAttributes(variants, calcs, context);
		showErrorsSummary(results);
		writeResults(variants, results);
	}
	

	private void showErrorsSummary(List<Result> results) {
		int errorCount = 0;
		for(int i = 0; i < results.size(); i++)
		{
			Result r = results.get(i);
			boolean hasErrors = false;
			for(VariantAttribute<?> attr : r.variantAttributes)
			{
				if(attr.error != null)
				{
					hasErrors = true;
					break;
				}
			}
			if(hasErrors)
				errorCount++;
		}
		if(errorCount > 0)
			context.getLogger().warning("Number of variants with processing errors (excluding skipped variants): " + errorCount);
	}


	private void initOutputFolder() throws IOException {
		Path outPath = Paths.get(context.params.outputFolder);
		if(!Files.exists(outPath))
			Files.createDirectories(outPath);		
	}


	private AppContext createContextForCommandLineApp(String[] args) throws ParseException, IOException {
		
		AppContext context = AppContext.commandLineContext();
		
		  CommandLineParser parser = new DefaultParser();
          Options options = new Options();

          Option opt = new Option("i", "input-vcf", true, "input vcf file");
          opt.setRequired(true);
          opt.setOptionalArg(false);
          options.addOption(opt);
          
          opt = new Option("o", "out", true, "output folder");
          opt.setRequired(true);
          opt.setOptionalArg(false);
          options.addOption(opt);
          
          opt = new Option("v", "vep", true, "VEP result file, optional. Will run VEP if not provided");
          opt.setRequired(false);
          opt.setOptionalArg(false);
          options.addOption(opt);
          
          CommandLine parsed = parser.parse(options, args);
          String[] cmd = parsed.getArgs();
          if (cmd.length > 0) {
                  usage(options);
                  System.exit(1);
          }
          
          context.params.inputVCF = parsed.getOptionValue('i');
          context.params.outputFolder = parsed.getOptionValue('o');
          context.params.providedVEPResults = parsed.getOptionValue('v');

          return context;
	}
	
	private void usage(Options options) {
		HelpFormatter formatter = new HelpFormatter();
		formatter.printHelp("mutationeffect", options);
	}
	
	private List<Variant> loadVariants() throws Exception {
		context.getLogger().info("Loading variants from " + context.params.inputVCF);
		List<Variant> variants = VCFReader.loadVariants(new File(context.params.inputVCF), context.getLogger());
		context.getLogger().info("Loaded " + variants.size() + " variants");
		
		Set<String> chrs = variants.stream().map(v->v.chr).collect(Collectors.toSet());
		ChrAlias naming = Data.getData(ChrAlias.class, context);
		String db = naming.deduceDatabase(chrs);
		context.getLogger().info("Chromosome names of input variants were identifed as " + db);
		if(!db.equals(naming.getMainDatabase()))
		{
			Map<String, String> matching = naming.getMatching(db, naming.getMainDatabase());
			context.getLogger().info("Converting chromosome names to " + naming.getMainDatabase());
			List<Variant> converted = new ArrayList<>();
			for(Variant v : variants)
			{
				String newChr = matching.get(v.chr);
				if(newChr == null)
				{
					context.getLogger().severe("Skipping variant " + v.id + ": unknown chromosome " + v.chr );
					continue;
				}
				v.chr = newChr;
				converted.add(v);
			}
			variants = converted;
		}
		
		return variants;
	}
	
	private void writeResults(List<Variant> variants, List<Result> results) throws IOException {
		File mainOutFile = new File(context.params.outputFolder, "result.json");
		writeResults(variants, results, mainOutFile);
		
		List<Variant> pvs1Variants = new ArrayList<>();
		List<Result> pvs1Results = new ArrayList<>();
		for(int i = 0; i < variants.size(); i++)
		{
			Variant v = variants.get(i);
			Result r = results.get(i);
			boolean pvs1Met = false;
			for(VariantAttribute<?> attr : r.variantAttributes)
			{
				if(attr.name.equals(PVS1Calc.ATTR_NAME) && attr.error == null)
				{
					PVS1Result pvs1 = (PVS1Result)attr.getValue();
					if(pvs1.strength.ordinal() > ACMGStrength.UNMET.ordinal())
						pvs1Met = true;
				}
			}
			if(pvs1Met)
			{
				pvs1Variants.add(v);
				pvs1Results.add(r);
			}
		}
		File pvs1OutFile = new File(context.params.outputFolder, "pvs1.json");
		writeResults(pvs1Variants, pvs1Results, pvs1OutFile);
	}


	private void writeResults(List<Variant> variants, List<Result> results, File outFile) throws IOException {
		
		
		context.getLogger().info("Writing results to " + outFile.getAbsolutePath());
		
		BufferedWriter writer = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(outFile), StandardCharsets.UTF_8));
		
		Map<String, Object> config = new HashMap<>();
		config.put(JsonGenerator.PRETTY_PRINTING, true);
		JsonWriterFactory factory = Json.createWriterFactory(config);
		
		
		for(int i = 0; i < variants.size(); i++)
		{
			Variant v = variants.get(i);
			Result r = results.get(i);

			JsonObject vJson = v.toJSON();
			JsonObjectBuilder objectBuilder = Json.createObjectBuilder(vJson);
			objectBuilder.add("attrs", r.toJSON());
			
			
			if(i == 0)
				writer.append("[\n");
			if(i > 0)
				writer.append(",\n");
		
			JsonWriter jsonWriter = factory.createWriter(writer);
			jsonWriter.writeObject(objectBuilder.build());
			
			if(i == variants.size() - 1)
				writer.append("]\n");
		}

		writer.close();
	}

}
