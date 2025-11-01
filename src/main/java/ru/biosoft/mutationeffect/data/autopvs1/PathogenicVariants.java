package ru.biosoft.mutationeffect.data.autopvs1;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.ChrAlias;
import ru.biosoft.mutationeffect.data.Data;

public class PathogenicVariants extends Data {
	File file;
	AppContext context;
	public void init(AppContext appContext) throws Exception
	{
		this.context = appContext;
		String fileName = appContext.config.dataFolderConfig.get("domain_autopvs1");
		this.file = new File(appContext.config.dataFolder, fileName);
	}

	public Map<String, Map<String, Double>> pathogenicDict;
	public void load() throws Exception
	{
			BufferedReader reader = new BufferedReader(new FileReader(file));
			String line;
			pathogenicDict = new HashMap<>();
			pathogenicDict.put("score", new HashMap<>());
			pathogenicDict.put("count", new HashMap<>());
			
			String originalChrDatabase = "ucsc";
			ChrAlias naming = Data.getData(ChrAlias.class, context);
			Map<String, String> matching = null;
			if(!originalChrDatabase.equals(naming.getMainDatabase()))
				matching = naming.getMatching(originalChrDatabase, naming.getMainDatabase());
			Set<String> missingChrs = new HashSet<>();
			
			while((line = reader.readLine()) != null) {
				if(line.startsWith("#"))
					continue;
				String[] parts = line.split("\t");
				String chr = parts[0];
				if(matching != null)
				{
					String  newChr = matching.get(chr);
					if(newChr == null)
					{
						missingChrs.add(chr);
						continue;
					}
					chr = newChr;
				}
				String key = chr + ":" + parts[1];
				double score;
				switch(parts[6])
				{
				case "4": case "3": case "2": score = 1; break;
				case "1": score = 0.5; break;
				default: score = 1/3;
				}
				pathogenicDict.get("score").compute(key, (k,v)->v==null?score:v+score);
				pathogenicDict.get("count").compute(key, (k,v)->v==null?1:v+1);

			}
			reader.close();
			
			for(String chr : missingChrs)
				context.getLogger().warning("Can not convert " + originalChrDatabase + " chromosome '" + chr + "' to " + naming.getMainDatabase() + ", will be skipped");

	}

}
